from __future__ import annotations

import contextlib
import importlib.util
import io
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path
from unittest import mock

import pandas as pd


SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "run_inference.py"
SPEC = importlib.util.spec_from_file_location("run_inference", SCRIPT)
inference = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(inference)


def dataset_info() -> dict:
    return {
        "dataset_name": "Dataset",
        "seq_col": ["sequence", "partner"],
        "label_col": "target",
        "splits": ["train", "test", "test_leftout"],
    }


class RunInferenceTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.run_dir = self.root / "run"
        self.agent_dir = self.run_dir / "agentomics" / "Collection__Dataset"
        self.inference_dir = self.run_dir / "inference" / "Collection__Dataset"
        (self.agent_dir / "best_iteration_snapshot").mkdir(parents=True)

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def test_discovers_both_test_splits_from_metadata(self) -> None:
        self.assertEqual(
            inference.available_test_splits(dataset_info()),
            ["test", "test_leftout"],
        )

    def test_test_csv_has_only_inference_columns(self) -> None:
        destination = self.root / "input.csv"
        frame = pd.DataFrame(
            {
                "id": ["test-1", "test-2"],
                "row_index": [4, 5],
                "sequence": ["AAAA", "CCCC"],
                "partner": ["GG", "TT"],
                "target": [0, 1],
            }
        )
        with mock.patch.object(inference.gbd, "load_dataset", return_value=frame):
            inference.stage_test_csv(
                "Collection", "Dataset", "test", destination, dataset_info()
            )

        staged = pd.read_csv(destination)
        self.assertEqual(
            staged.columns.tolist(), ["id", "sequence", "partner", "target"]
        )
        self.assertNotIn("row_index", staged.columns)

    def test_inference_command_passes_original_label_column(self) -> None:
        command = inference.inference_command(
            agent_dir=self.agent_dir,
            input_path=self.inference_dir / "test" / "input.csv",
            output_path=self.inference_dir / "test" / "predictions.csv",
            label="target",
            iteration_dir="best_iteration_snapshot",
            cpu_only=True,
        )
        self.assertEqual(command[command.index("--label-col") + 1], "target")
        self.assertIn("--cpu-only", command)

    def test_agent_directory_comes_directly_from_batch_run(self) -> None:
        resolved = inference.resolve_agent_dir(
            self.run_dir,
            "Collection",
            "Dataset",
            "best_iteration_snapshot",
        )
        self.assertEqual(resolved, self.agent_dir.resolve())

    def test_iteration_directory_cannot_escape_workspace(self) -> None:
        with self.assertRaisesRegex(ValueError, "must stay inside"):
            inference.resolve_agent_dir(
                self.run_dir,
                "Collection",
                "Dataset",
                "../outside",
            )

    def test_default_selection_uses_workspaces_present_in_run(self) -> None:
        core = {
            "Collection": {"Dataset": "task", "Missing": "task"},
        }
        with mock.patch.object(inference.gbd, "list_datasets", return_value=core):
            selected = inference.resolve_datasets(self.run_dir, None)
        self.assertEqual(selected, [("Collection", "Dataset")])

    def test_inference_outputs_are_outside_agentomics_workspace(self) -> None:
        output = io.StringIO()
        arguments = Namespace(
            iteration_dir="best_iteration_snapshot",
            cpu_only=True,
            dry_run=True,
            keep_going=False,
        )
        with (
            mock.patch.object(
                inference.gbd,
                "get_dataset_info",
                return_value=dataset_info(),
            ),
            contextlib.redirect_stdout(output),
        ):
            succeeded = inference.run_dataset(
                self.run_dir,
                "Collection",
                "Dataset",
                arguments,
            )

        self.assertTrue(succeeded)
        self.assertIn(
            str(self.inference_dir / "test" / "predictions.csv"),
            output.getvalue(),
        )
        self.assertNotIn(
            str(self.agent_dir / "inference"),
            output.getvalue(),
        )

    def test_inference_input_is_removed_after_each_split(self) -> None:
        frame = pd.DataFrame(
            {
                "id": ["test-1"],
                "row_index": [4],
                "sequence": ["AAAA"],
                "partner": ["GG"],
                "target": [1],
            }
        )
        input_paths = []

        def run_command(command, check):
            self.assertFalse(check)
            input_path = Path(command[command.index("--input") + 1])
            self.assertTrue(input_path.is_file())
            input_paths.append(input_path)
            return mock.Mock(returncode=0)

        arguments = Namespace(
            iteration_dir="best_iteration_snapshot",
            cpu_only=True,
            dry_run=False,
            keep_going=False,
        )
        with (
            mock.patch.object(
                inference.gbd,
                "get_dataset_info",
                return_value=dataset_info(),
            ),
            mock.patch.object(
                inference.gbd,
                "load_dataset",
                return_value=frame,
            ),
            mock.patch.object(
                inference.subprocess,
                "run",
                side_effect=run_command,
            ),
        ):
            succeeded = inference.run_dataset(
                self.run_dir,
                "Collection",
                "Dataset",
                arguments,
            )

        self.assertTrue(succeeded)
        self.assertEqual(len(input_paths), 2)
        self.assertTrue(all(not path.exists() for path in input_paths))


if __name__ == "__main__":
    unittest.main()
