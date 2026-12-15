"""Bounded synthetic HDF5/CSV tests; no native biological data are used."""
from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import h5py
import numpy as np
from scipy import sparse

import preflight_native as audit


STR = h5py.string_dtype("utf-8")


def strings(group, key, values):
    group.create_dataset(key, data=np.asarray(values, dtype=object), dtype=STR)


def frame(parent, name, ids):
    group = parent.create_group(name)
    group.attrs["encoding-type"] = "dataframe"
    group.attrs["_index"] = "_index"
    strings(group, "_index", ids)
    return group


def write_matrix(parent, name, array, encoding="dense"):
    if encoding == "dense":
        parent.create_dataset(name, data=array)
        return
    group = parent.create_group(name)
    group.attrs["encoding-type"] = encoding + "_matrix"
    matrix = sparse.csr_matrix(array) if encoding == "csr" else sparse.csc_matrix(array)
    group.attrs["shape"] = matrix.shape
    for key in ("data", "indices", "indptr"):
        group.create_dataset(key, data=getattr(matrix, key))


def metadata_only_RNA_matrix(parent, n_cells, n_genes):
    # Intentionally lacks data/indices/indptr: attempting to read RNA X fails.
    group = parent.create_group("X")
    group.attrs["encoding-type"] = "csr_matrix"
    group.attrs["shape"] = (n_cells, n_genes)


class NativePreflightTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.data = self.root / "data"
        self.data.mkdir()
        self.raw = self.data / "raw.h5ad"
        self.selected = self.data / "selected.h5mu"
        self.annotation = self.data / "annotations.csv.gz"
        self.contract_path = self.root / "contract.json"
        self.cells = ["IP_GFP:a", "IP_GFP:b", "IP_GFP:c", "GV_GFP:d", "GV_GFP:e", "GV_GFP:f"]
        self.mice = ["IP_GFP"] * 3 + ["GV_GFP"] * 3
        self.genes = ["G0", "G1", "G2", "G3"]
        self.assign = np.asarray([[1, 0, 0], [0, 0, 1], [1, 1, 1], [0, 1, 0], [0, 0, 1], [1, 0, 1]], dtype=np.int8)
        self.annotation_rows = [
            {"cell_id": c, "cell_annotation": "Arterial endothelial cells" if i in (0, 3) else ("aCap" if i == 2 else "Other"), "leiden": "7" if i in (0, 3) else ("6" if i == 2 else "0")}
            for i, c in enumerate(self.cells)
        ]
        self.contract = {
            "native_base_path": "/documented/native",
            "preflight_expected": {"cells": 6, "programs": 2, "guide_features": 3, "rna_genes": 4, "mice_counts": {"IP_GFP": 3, "GV_GFP": 3}, "target_symbols": ["A", "B"]},
            "annotation_expected": {"arterial_cells": 2},
            "artifacts": [
                {"artifact_id": "selected_cnmf_h5mu", "sherlock_path": "/documented/native/selected.h5mu", "required_for": ["all_cells"]},
                {"artifact_id": "combined_cnmf_input", "sherlock_path": "/documented/native/raw.h5ad", "required_for": ["all_cells"]},
                {"artifact_id": "annotated_cell_assignments", "sherlock_path": "/documented/native/annotations.csv.gz", "required_for": ["arterial"]},
                {"artifact_id": "template", "sherlock_path": "/documented/native/{mouse}/transfer"},
                {"artifact_id": "optional_missing", "sherlock_path": "/documented/native/absent.txt", "required_for": []},
            ],
        }
        self.write_inputs()
        self.write_annotation()
        self.write_contract()

    def write_contract(self):
        self.contract_path.write_text(json.dumps(self.contract))

    def obs(self, parent):
        group = frame(parent, "obs", self.cells)
        categorical = group.create_group("sample_id")
        categorical.attrs["encoding-type"] = "categorical"
        categorical.create_dataset("codes", data=np.asarray([0, 0, 0, 1, 1, 1], dtype=np.int8))
        strings(categorical, "categories", ["IP_GFP", "GV_GFP"])
        strings(group, "barcode", [c.split(":")[1] for c in self.cells])
        group.create_dataset("n_assigned_guides", data=self.assign.sum(axis=1))
        for key, value in {"pct_counts_mt": 1.2, "pct_counts_ribo": 4.1, "total_counts": 1000.0, "n_genes_by_counts": 500.0, "total_guide_umis": 20.0}.items():
            group.create_dataset(key, data=np.full(6, value))
        return group

    def var(self, parent):
        group = frame(parent, "var", self.genes)
        strings(group, "gene_ids", ["ENSMUSG" + str(i) for i in range(4)])

    def guide_metadata(self, parent, assignment_encoding):
        obsm = parent.create_group("obsm")
        write_matrix(obsm, "guide_assignments", self.assign, assignment_encoding)
        write_matrix(obsm, "target_assignments", self.assign, "csr")
        uns = parent.create_group("uns")
        strings(uns, "guide_names", ["a-guide", "b-guide", "ntc-guide"])
        strings(uns, "guide_targets", ["A", "B", "non-targeting"])
        strings(uns, "target_names", ["A", "B", "non-targeting"])
        return uns

    def write_inputs(self, usage_encoding="dense", assignment_encoding="dense"):
        with h5py.File(self.raw, "w") as raw:
            self.obs(raw)
            self.var(raw)
            metadata_only_RNA_matrix(raw, 6, 4)
            self.guide_metadata(raw, "csr")
        with h5py.File(self.selected, "w") as selected:
            mods = selected.create_group("mod")
            rna = mods.create_group("rna")
            self.obs(rna)
            self.var(rna)
            metadata_only_RNA_matrix(rna, 6, 4)
            programs = mods.create_group("cNMF")
            self.obs(programs)
            frame(programs, "var", ["P0", "P1"])
            write_matrix(programs, "X", np.asarray([[0.2, 0.8]] * 6), usage_encoding)
            uns = self.guide_metadata(programs, assignment_encoding)
            strings(uns, "var_names", self.genes)
            varm = programs.create_group("varm")
            write_matrix(varm, "loadings", np.asarray([[1, 2, 3, 4], [4, 3, 2, 1]], dtype=float), "dense")

    def write_annotation(self, rows=None):
        # Reverse rows to prove exact ID joins, not accidental positional joins.
        rows = self.annotation_rows[::-1] if rows is None else rows
        with gzip.open(self.annotation, "wt", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["cell_id", "cell_annotation", "leiden"])
            writer.writeheader()
            writer.writerows(rows)

    def run_audit(self, name="out", full_hash=False):
        return audit.run_preflight(self.contract_path, self.root / name, self.data, full_hash)

    def read_coverage(self, name="out"):
        with (self.root / name / "mouse_target_subtype_coverage.tsv").open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_success_and_high_moi_coverage_without_RNA_reads(self):
        before = (audit.file_hash(self.raw), audit.file_hash(self.selected), audit.file_hash(self.annotation))
        code, receipt = self.run_audit(full_hash=True)
        self.assertEqual(code, 0)
        self.assertTrue(receipt["gates"]["all_cells_input_contract"])
        self.assertTrue(receipt["gates"]["arterial_input_contract"])
        self.assertFalse(receipt["gates"]["native_fitting_ready"])
        self.assertEqual(receipt["core_checks"]["program_ids"], ["P0", "P1"])
        self.assertFalse(receipt["whole_RNA_X_or_counts_read"])
        self.assertFalse(receipt["annotation"]["source_row_order_equals_selected"])
        self.assertEqual(before, (audit.file_hash(self.raw), audit.file_hash(self.selected), audit.file_hash(self.annotation)))
        inventory = {v["artifact_id"]: v for v in receipt["artifact_inventory"]}
        self.assertEqual(inventory["template"]["status"], "template_not_expanded")
        self.assertEqual(inventory["optional_missing"]["status"], "missing")
        self.assertEqual(inventory["combined_cnmf_input"]["file_sha256"], before[0])
        row = next(r for r in self.read_coverage() if r["mouse_id"] == "IP_GFP" and r["subtype"] == audit.ALL_CELLS and r["target_symbol"] == "A")
        self.assertEqual([int(row[k]) for k in ["n_cells", "n_exposed", "n_nonexposed", "n_ntc_only", "n_exposed_with_ntc", "n_exposed_with_other_active_targets"]], [3, 2, 1, 1, 1, 1])
        arterial_b = next(r for r in self.read_coverage() if r["mouse_id"] == "IP_GFP" and r["subtype"] == "Arterial endothelial cells" and r["target_symbol"] == "B")
        self.assertEqual(arterial_b["n_exposed"], "0")
        self.assertEqual(arterial_b["coverage_status"], "validated")

    def test_missing_annotation_blocks_only_arterial_gate(self):
        self.annotation.unlink()
        code, receipt = self.run_audit()
        self.assertEqual(code, 0)
        self.assertTrue(receipt["gates"]["all_cells_input_contract"])
        self.assertFalse(receipt["gates"]["arterial_input_contract"])
        arterial = receipt["coverage_summary"]["Arterial endothelial cells"]
        self.assertEqual(arterial, {"targets_with_observed_exposed_cells": 0, "status": "unavailable"})
        self.assertTrue(all(r["coverage_status"] == "annotation_unavailable" for r in self.read_coverage() if r["subtype"] == "Arterial endothelial cells"))
        self.assertTrue(all(r["n_exposed"] == "" for r in self.read_coverage() if r["subtype"] == "Arterial endothelial cells"))

    def test_historical_counts_mismatch_fails_without_rewriting(self):
        self.contract["preflight_expected"]["cells"] = 7
        self.contract["preflight_expected"]["mice_counts"]["IP_GFP"] = 4
        self.write_contract()
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("new release review", receipt["errors"][0]["message"])

    def test_cell_order_mismatch_is_not_silently_reordered(self):
        with h5py.File(self.raw, "r+") as raw:
            raw["obs/_index"][0], raw["obs/_index"][1] = self.cells[1], self.cells[0]
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("cell identity/order", receipt["errors"][0]["message"])

    def test_nonbinary_assignment_is_not_coerced(self):
        with h5py.File(self.selected, "r+") as selected:
            group = selected["mod/cNMF/obsm"]
            del group["guide_assignments"]
            bad = self.assign.astype(float)
            bad[0, 0] = 0.5
            group.create_dataset("guide_assignments", data=bad)
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("exactly binary", receipt["errors"][0]["message"])

    def test_duplicate_annotation_ID_fails(self):
        rows = [dict(r) for r in self.annotation_rows]
        rows[1]["cell_id"] = rows[0]["cell_id"]
        self.write_annotation(rows)
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertTrue(receipt["gates"]["all_cells_input_contract"])
        self.assertIn("one-to-one", receipt["errors"][0]["message"])

    def test_aCap_cannot_replace_arterial_label(self):
        rows = [dict(r) for r in self.annotation_rows]
        rows[0]["cell_annotation"] = "aCap"
        self.write_annotation(rows)
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("aCap is not arterial", receipt["errors"][0]["message"])

    def test_historical_arterial_count_mismatch(self):
        self.contract["annotation_expected"]["arterial_cells"] = 3
        self.write_contract()
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("new annotation release", receipt["errors"][0]["message"])

    def test_output_overwrite_is_refused(self):
        self.run_audit()
        before = (self.root / "out" / "receipt.json").read_bytes()
        with self.assertRaises(FileExistsError):
            self.run_audit()
        self.assertEqual(before, (self.root / "out" / "receipt.json").read_bytes())

    def test_bounded_matrix_read(self):
        with mock.patch.object(audit, "MAX_MATRIX_ELEMENTS", 2):
            code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("bounded-read limit", receipt["errors"][0]["message"])

    def test_gene_ID_metadata_required(self):
        with h5py.File(self.raw, "r+") as raw:
            del raw["var/gene_ids"]
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("gene_ids metadata missing", receipt["errors"][0]["message"])

    def test_CSC_usage_and_CSR_assignments(self):
        self.write_inputs(usage_encoding="csc", assignment_encoding="csr")
        code, receipt = self.run_audit()
        self.assertEqual(code, 0)
        self.assertTrue(receipt["gates"]["arterial_input_contract"])

    def test_target_symbols_not_case_coerced(self):
        for path, prefix in [(self.raw, ""), (self.selected, "mod/cNMF/")]:
            with h5py.File(path, "r+") as handle:
                handle[prefix + "uns/guide_targets"][0] = "a"
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("Historical target symbols differ", receipt["errors"][0]["message"])

    def test_annotation_header_not_auto_repaired(self):
        with gzip.open(self.annotation, "wt", newline="") as handle:
            handle.write("index,cell_annotation,leiden\nIP_GFP:a,Arterial endothelial cells,7\n")
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("no index-header repair", receipt["errors"][0]["message"])

    def test_missing_core_is_receipted(self):
        self.raw.unlink()
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertFalse(receipt["gates"]["all_cells_input_contract"])
        self.assertTrue((self.root / "out" / "receipt.json").exists())

    def test_required_covariate_missing(self):
        with h5py.File(self.raw, "r+") as raw:
            del raw["obs/pct_counts_ribo"]
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("Required first-stage covariate missing", receipt["errors"][0]["message"])

    def test_nonfinite_covariate_rejected(self):
        with h5py.File(self.raw, "r+") as raw:
            raw["obs/pct_counts_mt"][0] = float("nan")
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("finite and nonnegative", receipt["errors"][0]["message"])

    def test_selected_covariate_difference_is_reported_raw_authoritative(self):
        with h5py.File(self.selected, "r+") as selected:
            selected["mod/cNMF/obs/total_counts"][0] = 1001.0
        code, receipt = self.run_audit()
        self.assertEqual(code, 0)
        diff = receipt["core_checks"]["covariate_checks"]["selected_metadata_differences"]
        self.assertEqual(len(diff), 1)
        self.assertEqual(diff[0]["column"], "total_counts")
        self.assertEqual(diff[0]["max_absolute_difference"], 1.0)

    def test_loadings_axis_exact_symbol_resolution(self):
        labels = ["S0", "S1", "S2", "S3"]
        with h5py.File(self.selected, "r+") as selected:
            strings(selected["mod/rna/var"], "symbol", labels)
            selected["mod/cNMF/uns/var_names"][:] = labels
        code, receipt = self.run_audit()
        self.assertEqual(code, 0)
        self.assertEqual(receipt["core_checks"]["loadings_axis_mapping_methods"], {"symbol": 4})

    def test_ambiguous_loadings_axis_is_not_guessed(self):
        with h5py.File(self.selected, "r+") as selected:
            strings(selected["mod/rna/var"], "symbol", ["S0", "S0", "S2", "S3"])
            selected["mod/cNMF/uns/var_names"][:] = ["S0", "S1", "S2", "S3"]
        code, receipt = self.run_audit()
        self.assertEqual(code, 2)
        self.assertIn("explicit axis mapping required", receipt["errors"][0]["message"])


if __name__ == "__main__":
    unittest.main()
