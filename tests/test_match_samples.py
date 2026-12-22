import subprocess
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "bin" / "match_samples.awk"


class MatchSamples(unittest.TestCase):
    def run_script(self, iids, table, pcs=None, **variables):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "s.fam").write_text("".join(f"0 {i} 0 0 0 -9\n" for i in iids))
            args = ["awk", "-f", str(SCRIPT)]
            if table is not None:
                (tmp / "t.txt").write_text(table)
                args += ["-v", f"table={tmp / 't.txt'}"]
            if pcs is not None:
                (tmp / "p.txt").write_text(pcs)
                args += ["-v", f"pcfile={tmp / 'p.txt'}"]
            for key, value in variables.items():
                args += ["-v", f"{key}={value}"]
            return subprocess.run(args + [str(tmp / "s.fam")], capture_output=True, text=True)

    def rows(self, result):
        self.assertEqual(result.returncode, 0, result.stderr)
        return [line.split("\t") for line in result.stdout.splitlines()]

    def test_picks_the_named_column(self):
        r = self.run_script(["a", "b"], "FID IID B1 B2\na a 1 2\nb b 2 1\n", cols="B2", pheno=1)
        self.assertEqual(self.rows(r), [["#FID", "IID", "B2"], ["0", "a", "2"], ["0", "b", "1"]])

    def test_ids_sharing_a_prefix_or_value_are_not_confused(self):
        table = "FID IID B1\nS_1 S_1 1\nS_2 S_2 2\n1 1 7\n"
        r = self.run_script(["S_2", "1"], table, cols="B1")
        self.assertEqual(self.rows(r)[1:], [["0", "S_2", "2"], ["0", "1", "7"]])

    def test_doubled_id_falls_back_to_the_single_form(self):
        r = self.run_script(["HG1_HG1"], "FID IID B1\nHG1 HG1 2\n", cols="B1")
        self.assertEqual(self.rows(r)[1], ["0", "HG1_HG1", "2"])

    def test_zero_one_case_control_is_recoded(self):
        r = self.run_script(["a", "b", "c"], "FID IID B1\na a 0\nb b 1\nc c -9\n", cols="B1", pheno=1)
        self.assertEqual([row[2] for row in self.rows(r)[1:]], ["1", "2", "NA"])

    def test_quantitative_and_one_two_are_left_alone(self):
        r = self.run_script(["a", "b"], "FID IID Q\na a 0\nb b 2.5\n", cols="Q", pheno=1)
        self.assertEqual([row[2] for row in self.rows(r)[1:]], ["0", "2.5"])

    def test_covariates_by_number_range_and_all(self):
        table = "FID IID AGE SEX BMI\na a 30 1 20\n"
        self.assertEqual(self.rows(self.run_script(["a"], table, cols="3-4"))[0][2:], ["AGE", "SEX"])
        self.assertEqual(self.rows(self.run_script(["a"], table))[0][2:], ["AGE", "SEX", "BMI"])

    def test_principal_components_are_appended(self):
        pcs = "#FID IID PC1 PC2 PC3\n0 a 0.1 0.2 0.3\n0 b 0.4 0.5 0.6\n"
        r = self.run_script(["a", "b"], "FID IID AGE\nb b 40\na a 30\n", pcs=pcs, npcs=2)
        self.assertEqual(self.rows(r), [["#FID", "IID", "AGE", "GenPC1", "GenPC2"],
                                        ["0", "a", "30", "0.1", "0.2"],
                                        ["0", "b", "40", "0.4", "0.5"]])
        alone = self.run_script(["a"], None, pcs="#IID PC1\na 0.1\n", npcs=4)
        self.assertEqual(self.rows(alone), [["#FID", "IID", "GenPC1"], ["0", "a", "0.1"]])

    def test_unknown_column_and_no_match_fail_clearly(self):
        r = self.run_script(["a"], "FID IID B1\na a 1\n", cols="B9")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("B9", r.stderr)
        r = self.run_script(["zzz"], "FID IID B1\na a 1\n", cols="B1", pheno=1)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("No sample IDs", r.stderr)
        self.assertEqual(r.stdout, "")


if __name__ == "__main__":
    unittest.main()
