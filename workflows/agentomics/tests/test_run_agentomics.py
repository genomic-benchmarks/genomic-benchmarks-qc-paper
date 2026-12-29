from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pandas as pd


SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "run_agentomics.py"
SPEC = importlib.util.spec_from_file_location("run_agentomics", SCRIPT)
runner = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(runner)


def dataset_info(*, validation: bool = True) -> dict:
    return {
        "dataset_name": "Dataset",
        "task_description": "Predict whether a sequence is active.",
        "task_type": "Binary classification",
        "seq_col": ["sequence"],
        "label_col": "target",
        "label_categories": {"0": "negative", "1": "positive"},
        "scoring_metric": "Average precision score",
        "species": "Species example",
        "molecular_level": "DNA",
        "task_category": "Sequence Annotation",
        "splits": ["train", "val"] if validation else ["train"],
        "source_doi": "must-not-appear",
    }


class RunAgentomicsTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def test_loads_workflow_environment_without_overriding_exports(self) -> None:
        with mock.patch.object(runner, "load_dotenv") as load_dotenv:
            runner.load_workflow_environment()
        load_dotenv.assert_called_once_with(
            runner.WORKFLOW_DIR / ".env", override=False
        )

    def test_core_set_is_default(self) -> None:
        available = {
            "Collection": {"Dataset": "task", "Second": "task"},
        }
        with mock.patch.object(runner.gbd, "list_datasets", return_value=available):
            selected = runner.resolve_datasets(None)
        self.assertEqual(
            selected,
            [("Collection", "Dataset"), ("Collection", "Second")],
        )

    def test_metadata_is_derived_for_agentomics(self) -> None:
        metadata = runner.agentomics_metadata(dataset_info())
        self.assertEqual(
            metadata,
            {
                "task_type": "classification",
                "label_column": "target",
                "id_column": "id",
                "negative_class": "0",
                "positive_class": "1",
            },
        )

    def test_description_uses_package_metadata_without_attribution(self) -> None:
        description = runner.dataset_description(
            "Collection", "Dataset", dataset_info()
        )
        self.assertIn("Predict whether a sequence is active.", description)
        self.assertIn("- Input column(s): `sequence`", description)
        self.assertIn("- Evaluation metric: Average precision score", description)
        self.assertNotIn("DOI", description)
        self.assertNotIn("must-not-appear", description)

    def test_stages_flat_csv_dataset_and_drops_other_columns(self) -> None:
        frame = pd.DataFrame(
            {
                "id": ["a", "b"],
                "row_index": [4, 5],
                "sequence": ["AAAA", "CCCC"],
                "target": [0, 1],
                "extra": ["x", "y"],
            }
        )
        source = self.root / "source.csv"
        frame.to_csv(source, index=False)
        with (
            mock.patch.object(runner.gbd, "download_dataset", return_value=source),
            mock.patch.object(runner, "CSV_CHUNK_ROWS", 1),
        ):
            target = runner.stage_dataset(
                "Collection",
                "Dataset",
                self.root / "datasets",
                dataset_info(),
            )

        self.assertEqual(
            {path.name for path in target.iterdir()},
            {
                "train.csv",
                "validation.csv",
                "metadata.json",
                "dataset_description.md",
            },
        )
        train = pd.read_csv(target / "train.csv")
        self.assertEqual(train.columns.tolist(), ["id", "sequence", "target"])
        self.assertEqual(
            json.loads((target / "metadata.json").read_text()),
            runner.agentomics_metadata(dataset_info()),
        )

    def test_train_only_dataset_has_no_validation_csv(self) -> None:
        frame = pd.DataFrame(
            {"id": ["a"], "sequence": ["AAAA"], "target": [1]}
        )
        source = self.root / "source.csv"
        frame.to_csv(source, index=False)
        with mock.patch.object(runner.gbd, "download_dataset", return_value=source):
            target = runner.stage_dataset(
                "Collection",
                "Dataset",
                self.root / "datasets",
                dataset_info(validation=False),
            )
        self.assertFalse((target / "validation.csv").exists())

    def test_unexpected_existing_dataset_directory_is_not_deleted(self) -> None:
        target = self.root / "datasets" / "Collection__Dataset"
        (target / "train").mkdir(parents=True)
        with self.assertRaisesRegex(RuntimeError, "will not delete"):
            runner.stage_dataset(
                "Collection", "Dataset", self.root / "datasets", dataset_info()
            )
        self.assertTrue((target / "train").is_dir())

    def test_command_contains_derived_and_forwarded_arguments(self) -> None:
        command = runner.agentomics_command(
            "Collection",
            "Dataset",
            dataset_info(),
            self.root / "datasets",
            self.root / "run" / "Collection__Dataset",
            "gpt-test",
            3,
            True,
            123,
            2,
        )
        self.assertIn("codex", command)
        self.assertEqual(command[command.index("--task-type") + 1], "classification")
        self.assertEqual(command[command.index("--val-metric") + 1], "AUPRC")
        self.assertEqual(command[command.index("--run-python-timeout") + 1], "123")
        self.assertEqual(command[command.index("--exploration-iterations") + 1], "2")
        self.assertIn("--cpu-only", command)

    def test_run_label_cannot_create_nested_directories(self) -> None:
        with self.assertRaisesRegex(ValueError, "Unsafe run label"):
            runner.default_run_directory(self.root / "runs", "../results")

    def test_dry_run_does_not_stage_or_launch(self) -> None:
        output = io.StringIO()
        with (
            mock.patch.object(runner.gbd, "get_dataset_info", return_value=dataset_info()),
            mock.patch.object(runner, "stage_dataset") as stage,
            mock.patch.object(runner.subprocess, "run") as subprocess_run,
            contextlib.redirect_stdout(output),
        ):
            result = runner.main(
                [
                    "--dataset",
                    "Collection/Dataset",
                    "--model",
                    "gpt-test",
                    "--dry-run",
                ]
            )
        self.assertEqual(result, 0)
        stage.assert_not_called()
        subprocess_run.assert_not_called()
        self.assertIn("agentomics-check-dataset", output.getvalue())
        self.assertIn("agentomics-run", output.getvalue())


if __name__ == "__main__":
    unittest.main()
