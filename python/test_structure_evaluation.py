"""Regression tests for scientific evaluation units, assignment, and read evidence."""
import itertools
import contextlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from interval_coverage import truth_path_fractions
from junction_support import splice_junctions, transcript_strand
from transcript_matching import Transcript, chain_key, known_ids, match_transcripts, union_loci
from sirv_discovery_pr import score_withheld
import eval_gtf
import bootstrap_ci


def tx(start=100, end=400, chrom="chr1", strand="+"):
    return Transcript(chrom,strand,((start,200),(300,end)))


class MatchingTests(unittest.TestCase):
    def test_duplicate_predictions_do_not_inflate_recovery(self):
        truth={"t":tx()}
        self.assertEqual(len(match_transcripts({"a":tx(),"b":tx()},truth)),1)

    def test_endpoint_variants_preserved_and_nearest_pairing(self):
        truth={"wide":tx(100,420),"short":tx(120,400)}
        pred={"b":tx(100,420),"a":tx(120,400)}
        self.assertEqual(match_transcripts(pred,truth,0),{"a":"short","b":"wide"})
        self.assertEqual(len({chain_key(t) for t in truth.values()}),1)

    def test_augmenting_assignment_beats_greedy(self):
        truth={"t1":tx(),"t2":tx(110,410)}
        pred={"flexible":tx(105,405),"restricted":tx()}
        self.assertEqual(match_transcripts(pred,truth,5),{"flexible":"t2","restricted":"t1"})

    def test_chromosome_and_strand_are_identity(self):
        truth={"t":tx()}
        self.assertFalse(match_transcripts({"x":tx(chrom="chr2"),"y":tx(strand="-")},truth))

    def test_tolerance_monotonic_and_end_errors(self):
        truth={"a":tx(),"b":tx(120,420)}
        pred={"a":tx(101,401),"b":tx(118,418),"c":tx(150,450)}
        sizes=[len(match_transcripts(pred,truth,w)) for w in (0,1,2,5,50)]
        self.assertEqual(sizes,sorted(sizes))
        self.assertEqual(sizes[-1],2)

    def test_maximum_cardinality_against_exhaustive_small_graphs(self):
        truth={str(i):tx(i+100,i+400) for i in range(3)}
        for offsets in itertools.product(range(4),repeat=3):
            pred={str(i):tx(o+100,o+400) for i,o in enumerate(offsets)}
            got=len(match_transcripts(pred,truth,1))
            expected=max(sum(abs(offsets[i]-p[i])<=1 for i in range(3)) for p in itertools.permutations(range(3)))
            self.assertEqual(got,expected)

    def test_union_locus_crosses_bins_but_not_strands(self):
        a=Transcript("chr1","+",((900_000,1_050_000),))
        b=Transcript("chr1","+",((1_000_000,1_200_000),))
        c=Transcript("chr1","-",((1_000_000,1_200_000),))
        assignment,units=union_loci({"truth":{"a":a},"method":{"b":b,"c":c}})
        self.assertEqual(assignment[("truth","a")],assignment[("method","b")])
        self.assertNotEqual(assignment[("truth","a")],assignment[("method","c")])
        self.assertEqual(len(units),2)

    def test_mono_requires_reciprocal_overlap(self):
        truth={"t":Transcript("chr1","+",((0,100),))}
        self.assertFalse(match_transcripts({"q":Transcript("chr1","+",((90,190),))},truth))
        self.assertEqual(known_ids({"q":Transcript("chr1","+",((5,105),))},truth,10),{"q"})

    def test_sirv_novelty_is_structural_and_withheld_variants_remain(self):
        truth={"known":tx(),"omitted":tx(110,410),"mono":Transcript("chr2","+",((100,200),))}
        annotation={"arbitrary":tx()}
        pred={"NotBambu":tx(110,410),"NoToolPrefix":Transcript("chr2","+",((100,200),))}
        row=score_withheld(pred,truth,annotation,{"omitted","mono"},50,50)
        self.assertEqual(row["withheld_total"],2)
        self.assertEqual(row["withheld_indistinguishable_from_annotation"],1)
        self.assertEqual(row["recovered"],1)
        exact=score_withheld(pred,truth,annotation,{"omitted","mono"},50,0)
        self.assertEqual(exact["recovered"],2)


class EvidenceTests(unittest.TestCase):
    def test_deletions_are_not_introns(self):
        self.assertEqual(splice_junctions([(0,30),(2,50),(0,30)],100),set())
        self.assertEqual(splice_junctions([(0,30),(3,50),(0,30)],100),{(130,180)})

    def test_insertions_do_not_create_junctions_and_short_anchor_rejected(self):
        self.assertEqual(splice_junctions([(0,30),(1,5),(0,30)],100),set())
        self.assertEqual(splice_junctions([(0,9),(3,50),(0,30)],100),set())
        self.assertEqual(splice_junctions([(0,20),(2,10),(3,50),(0,30)],100),{(130,180)})

    def test_unmappable_and_unreported_truth_stay_in_denominator(self):
        tc=pd.DataFrame(dict(transcript=["called","unreported","unmappable","outside"],
                             in_locus=[True,True,True,False],locus=["L","L","L","."],path=["0-1","0-2",np.nan,"."]))
        fractions,total=truth_path_fractions(tc,pd.Series({"called":60.,"unreported":10.,"unmappable":30.,"outside":100.}))
        self.assertEqual(total["L"],100.)
        self.assertAlmostEqual(fractions[("L","0-1")],0.6)
        self.assertAlmostEqual(fractions.sum(),0.7)

    def test_duplicate_path_truth_mass_is_pooled(self):
        tc=pd.DataFrame(dict(transcript=["a","b"],in_locus=[True,True],locus=["L","L"],path=["0-1","0-1"]))
        fractions,_=truth_path_fractions(tc,pd.Series({"a":2.,"b":3.}))
        self.assertEqual(fractions[("L","0-1")],1.)


class CliTests(unittest.TestCase):
    def test_gtf_to_bootstrap_preserves_empty_method_and_duplicate_penalty(self):
        scratch=Path(__file__).resolve().parents[1]/"cache/red_team/tests"
        scratch.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=scratch) as temp:
            folder=Path(temp)
            def write(name,tids):
                p=folder/name
                p.write_text("".join(f'chr1\ttest\texon\t{s}\t{e}\t.\t+\t.\ttranscript_id "{tid}";\n'
                                     for tid in tids for s,e in ((101,200),(301,400))))
                return p
            truth=write("truth.gtf",["t"])
            pred=write("pred.gtf",["q1","q2"])
            empty=write("empty.gtf",[])
            out=folder/"eval.tsv"
            with patch("sys.argv",["eval_gtf","--truth",str(truth),"--pred",f"method={pred}",f"empty={empty}","--per-pred","--out",str(out)]),contextlib.redirect_stdout(io.StringIO()):
                eval_gtf.main()
            result=pd.read_csv(out,sep="\t")
            row=result[(result.method=="method")&(result.metric=="full")].iloc[0]
            self.assertEqual((row.n_pred,row.tp_pred,row.tp_truth,row.precision),(2,1,1,.5))
            self.assertTrue((folder/"eval.per_truth.tsv").exists())
            with patch("sys.argv",["bootstrap_ci","--per-truth",str(folder/"eval.per_truth.tsv"),"--per-pred",str(folder/"eval.per_pred.tsv"),"--n","10","--out",str(folder/"ci.tsv")]),contextlib.redirect_stdout(io.StringIO()):
                bootstrap_ci.main()
            ci=pd.read_csv(folder/"ci.tsv",sep="\t").set_index("method")
            self.assertEqual(ci.loc["empty","f1"],0.)
            self.assertEqual(ci.loc["method","resampling_unit"],"union_locus")


if __name__=="__main__":
    unittest.main()
