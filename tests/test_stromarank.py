"""Synthetic unit and CLI checks for StromaRank. Run with Python 3.10+."""
import io
import sys
from pathlib import Path
from contextlib import redirect_stderr
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from stromarank import core as pa
from make_synthetic import make
import json
import subprocess


class StromaRankTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = TemporaryDirectory()
        cls.folder = Path(cls.tmp.name)/"inputs"
        make(cls.folder)
        cls.x = pa.read_expression(cls.folder/"cohort.tsv").astype(float)
        cls.m = pa.read_tsv(cls.folder/"cohort_metadata.tsv")
        cls.y = pa.read_expression(cls.folder/"tissue.tsv").astype(float)
        cls.z = pa.read_tsv(cls.folder/"tissue_metadata.tsv")
        cls.beta, cls.domain, cls.cal = pa.parameters()

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def cohort(self,x=None,m=None):
        return pa.cohort(self.x if x is None else x,self.m if m is None else m,scale="normalized")

    def tissue(self,y=None,z=None):
        return pa.tissue(self.y if y is None else y,self.z if z is None else z,scale="gene-counts")

    def test_frozen_files_and_shared_terms(self):
        self.assertEqual(self.beta.shape,(37,2))
        self.assertTrue(self.beta.ne(0).sum().eq(20).all())
        self.assertEqual(self.beta.ne(0).all(axis=1).sum(),3)
        with patch.dict(pa.HASHES,{"panels.tsv":"0"*64}):
            with self.assertRaisesRegex(pa.AuditError,"Frozen file"):
                self.cohort()

    def test_all_assay_then_mask(self):
        out = self.cohort()
        self.assertEqual(len(out["scores"]),8)
        self.assertEqual(len(out["movement"]),7)
        self.assertEqual(len(out["pairs"]),1)
        self.assertEqual((out["pairs"].iloc[0][["assay","clinical","deaths5","risk5"]].tolist()),[8,7,3,3])
        x = self.x.copy()
        x["S007"] += 200
        shifted = self.cohort(x)
        self.assertFalse(np.allclose(out["scores"].P.iloc[:6],shifted["scores"].P.iloc[:6]))
        for p in ["P","U"]:
            vals = []
            for i in range(x.shape[1]):
                vals.append(sum(self.beta.loc[g,p]*(x.loc[g].iloc[i]-np.mean(x.loc[g]))/
                                np.std(x.loc[g],ddof=1) for g in self.beta.index))
            np.testing.assert_allclose(shifted["scores"][p],vals,atol=1e-12,rtol=0)

    def test_strict_timing_and_equal_pair_weight(self):
        # 1y death precedes 6 others, 3y death precedes 4, 5y death precedes 2.
        # The death at 8y contributes no earlier event. Equal follow-up is excluded.
        output = self.cohort()
        row = output["pairs"].iloc[0]
        self.assertEqual(row.den,12)
        self.assertAlmostEqual(row.D1,row.P-row.U)
        self.assertEqual(row.strict_reversals,row.Ponly+row.Uonly)
        self.assertAlmostEqual(row.D1*row.den,row.Ponly-row.Uonly+(row.halfP-row.halfU)/2)
        m = output["movement"]
        self.assertAlmostEqual(m.signed.mean(),0)
        self.assertAlmostEqual(m.absolute.median(),output["movement_summary"].iloc[0]["median"])

    def test_score_ties_both_directions(self):
        s = pd.DataFrame({"P":[3,1,4,3,3,3], "U":[2,3,1,3,1,2]})
        f = pd.DataFrame({"time":[5,6,6,6,6,6], "event":[1,1,1,1,1,1]})
        r = pa.summarize_pairs(s,f,6).iloc[0]
        self.assertEqual(r.den,5)
        self.assertEqual([r.Ponly,r.Uonly,r.halfP,r.halfU,r.bothTie],[1,1,1,1,1])
        self.assertAlmostEqual(r.D1,0)
        self.assertAlmostEqual(r.reverse,.4)
        self.assertAlmostEqual(r.Pwin,.5)
        s.U = s.P
        self.assertTrue(np.isnan(pa.summarize_pairs(s,f,6).iloc[0].Pwin))

    def test_missing_gene_and_constant_gene(self):
        with self.assertRaisesRegex(pa.AuditError,"SLC16A3"):
            self.cohort(self.x.drop(index="SLC16A3"))
        x = self.x.copy()
        x.loc["PLAUR"] = 1.
        with self.assertRaisesRegex(pa.AuditError,"Constant"):
            self.cohort(x)
        with self.assertRaisesRegex(pa.AuditError,"SLC16A3"):
            self.tissue(self.y.drop(index="SLC16A3"))

    def test_scale_and_nonfinite_guards(self):
        for s in ["raw","gene-counts","bad","rank"]:
            with self.assertRaises(pa.AuditError):
                pa.cohort(self.x,self.m,scale=s)
        for bad in [np.inf,np.nan]:
            with self.assertRaises(pa.AuditError):
                self.cohort(self.x.mask(self.x==self.x.iat[0,0],bad))
        with self.assertRaises(pa.AuditError):
            self.tissue(self.y+.2)

    def test_patient_and_assay_guards(self):
        for bad in [self.m.iloc[:-1],self.m.drop(columns="eligible"), self.m.drop(columns="patient")]:
            with self.assertRaises(pa.AuditError):
                self.cohort(m=bad)
        for col,val in [("sample","S001"),("patient","P00"),("patient",""),("eligible","x")]:
            md = self.m.copy()
            md.loc[6,col] = val
            with self.assertRaises(pa.AuditError):
                self.cohort(m=md)
        for col,val in [("event","2"),("time","0"),("time","nan")]:
            md = self.m.copy()
            md.loc[0,col] = val
            with self.assertRaises(pa.AuditError):
                self.cohort(m=md)
        with self.assertRaisesRegex(pa.AuditError,"No comparable"):
            self.cohort(m=self.m.assign(event="0"))

        dup = self.m.copy(); dup.loc[1, "patient"] = dup.loc[0, "patient"]
        with self.assertRaisesRegex(pa.AuditError, "Duplicate patient"):
            self.cohort(m=dup)

    def test_headers_and_identifiers(self):
        dest = self.folder/"bad_header.tsv"
        for h in ["Gene\tS\tS","Gene\tS\t","Gene\tS\t S"]:
            dest.write_text(h+"\nA\t1\t2\n")
            with self.assertRaises(pa.AuditError):
                pa.read_expression(dest)
        with self.assertRaises(pa.AuditError):
            self.cohort(pd.concat([self.x,self.x.iloc[:1]]))
        with self.assertRaises(pa.AuditError):
            self.cohort(pd.concat([self.x,self.x.iloc[:,:1]],axis=1))
        dest.write_text("sample\tpatient\n001\t003\n")
        self.assertEqual(pa.read_tsv(dest).iloc[0,0],"001")

    def test_order_and_nonpanel_rows(self):
        out = self.cohort()
        rev = self.cohort(self.x.iloc[::-1,::-1], self.m.iloc[::-1])
        pd.testing.assert_frame_equal(out["pairs"],rev["pairs"])
        extra = self.y.copy()
        extra.loc["EXTRA_TEST"] = 10
        y = self.tissue(extra.iloc[::-1,::-1],self.z.iloc[::-1])
        pd.testing.assert_frame_equal(self.tissue()["tissue"],y["tissue"])

    def test_shared_domain_and_pair_direction(self):
        out = self.tissue()
        y = self.y
        for p in ["P","U"]:
            manual = []
            for s in y:
                score = 0.
                for gene in self.beta.index[self.beta[p]>0]:
                    a = y.loc[gene,s]
                    q = ((y[s]<a).sum()+.5*(y[s]==a).sum())/len(y)
                    score += self.beta.loc[gene,p]*(q-self.cal.loc[gene,"mu"])/self.cal.loc[gene,"sig"]
                manual.append(score)
            np.testing.assert_allclose(out["scores"][p],manual,rtol=0,atol=1e-12)
        details = out["tissue_pairs"]
        shift = details.P-details.U
        self.assertAlmostEqual(out["tissue"].iloc[2].estimate,shift.median())
        swap = self.z.copy()
        swap.compartment = swap.compartment.map({"epithelial":"stroma","stroma":"epithelial"})
        np.testing.assert_allclose(self.tissue(z=swap)["tissue"].estimate,-out["tissue"].estimate)

    def test_domain_boundary(self):
        other = self.y.index.difference(self.beta.index)
        limit = 15249
        x = self.y.loc[list(self.beta.index)+list(other[:limit-37])]
        self.assertEqual(self.tissue(x)["coverage"].domain_observed.iloc[0],limit)
        with self.assertRaisesRegex(pa.AuditError,"below 90%"):
            self.tissue(x.iloc[:-1])

    def test_pair_identity_and_missing_tissue(self):
        for z in [self.z.assign(compartment="stroma"), self.z.iloc[1:]]:
            with self.assertRaises(pa.AuditError):
                self.tissue(z=z)
        with self.assertRaises(pa.AuditError):
            self.tissue(self.y.iloc[:,1:],self.z.iloc[1:])

    def test_cli_and_output_protection(self):
        for mode,scale in [("cohort","normalized"),("tissue","gene-counts")]:
            dest = self.folder/("outputs_"+mode)
            args = [mode,"--matrix",str(self.folder/(mode+".tsv")),"--metadata",
                    str(self.folder/(mode+"_metadata.tsv")),"--scale",scale,"--out",str(dest)]
            self.assertEqual(pa.main(args),0)
            self.assertTrue((dest/"run.json").is_file())
            self.assertTrue((dest/"scores.tsv").is_file())
            with redirect_stderr(io.StringIO()):
                self.assertEqual(pa.main(args),2)
        args = ["cohort","--matrix",str(self.folder/"cohort.tsv"),"--metadata",
                str(self.folder/"tissue_metadata.tsv"),"--scale","normalized","--out",str(self.folder/"failure")]
        with redirect_stderr(io.StringIO()):
            self.assertEqual(pa.main(args),2)
        self.assertFalse((self.folder/"failure").exists())



    def test_module_interface_and_outputs(self):
        for mode, scale, table in [("tissue", "gene-counts", "tissue"), ("cohort", "normalized", "pairs")]:
            with TemporaryDirectory() as td:
                dest = Path(td)/mode
                invoke = [sys.executable, "-m", "stromarank", mode,
                          "--matrix", str(self.folder/(mode+".tsv")),
                          "--metadata", str(self.folder/(mode+"_metadata.tsv")),
                          "--scale", scale, "--out", str(dest)]
                result = subprocess.run(invoke, cwd=ROOT, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn("StromaRank", result.stdout)
                log = json.loads((dest/"run.json").read_text())
                self.assertEqual(log["tool"], "StromaRank")
                self.assertEqual(log["code_sha256"], pa.digest(pa.__file__))
                self.assertEqual(log["parameters_sha256"], pa.HASHES)
                expected = pd.read_table(ROOT/"examples"/mode/(table+".tsv"))
                actual = pd.read_table(dest/(table+".tsv"))
                pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-10, atol=1e-12)

if __name__ == "__main__":
    unittest.main(verbosity=2)
