"""Weight-free long-sequence tests. No calls to published predictors."""
import unittest
from unittest.mock import patch
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np

from enzyme_miner.enzymind_longseq import METHODS, parent_key, scope_for, summarize, valid_cached
from enzyme_miner.enzymind_p1 import P1, predict_p1
from enzyme_miner.long_sequence import (aggregate_scores, aligned_windows, coverage_weights, covered_residues,
                                        five_fold_probability, fragment_id, split_plan, stitch)
from tools.enzymind_longseq_data import evaluate


def row(seq):
    return dict(sequence=seq,sequence_id=fragment_id(seq))


class Windows(unittest.TestCase):
    def test_limits(self):
        for n,count in [(1,1),(510,1),(511,1),(1021,1),(1022,1),(1023,2),(1533,2),
                        (1534,3),(1745,3),(5488,10),(9876,19)]:
            spans=aligned_windows(n,1022)
            self.assertEqual(len(spans),count)
            self.assertEqual((spans[0][0],spans[-1][1]),(0,n))
            self.assertEqual(covered_residues(n,spans),n)
            self.assertTrue(all(b-a==min(n,1022) for a,b in spans))
            self.assertTrue(all(0<c-a<=511 for (a,_),(c,_) in zip(spans,spans[1:])))
            self.assertAlmostEqual(sum(coverage_weights(n,spans)),1)
        for args in [(0,1022),(5,1),(-1,510)]:
            with self.assertRaises(ValueError):
                aligned_windows(*args)
        self.assertEqual(aligned_windows(1023,1022),[(0,1022),(1,1023)])
        self.assertEqual(len(split_plan("A"*511,510)),1)
        self.assertEqual(len(split_plan("A"*511,510,force=True)),2)
        with self.assertRaises(ValueError):
            coverage_weights(8,[(0,2),(3,8)])
        with self.assertRaises(ValueError):
            split_plan("A*G",1022)

    def test_f4gy55_geometry(self):
        self.assertEqual(len(aligned_windows(1745,510)),6)
        spans=aligned_windows(1745,1022)
        self.assertEqual(spans,[(0,1022),(362,1384),(723,1745)])
        weights=coverage_weights(1745,spans)
        np.testing.assert_allclose(weights,[.3680038204,.2642788921,.3677172875],atol=1e-10,rtol=0)
        count=np.zeros(1745)
        for a,b in spans:
            count[a:b]+=1
        per_position=np.zeros_like(count)
        for a,b in spans:
            per_position[a:b]+=1/count[a:b]
        np.testing.assert_allclose(per_position,1.)

    def test_duplicates_prefix_and_order(self):
        s="A"*1745
        a,b=[split_plan(x,1022) for x in (s,s[:-1]+"G")]
        self.assertEqual(a[0][2],b[0][2])
        self.assertNotEqual(a[-1][2],b[-1][2])
        values={b[-1][2]:9.,a[0][2]:1.}
        self.assertAlmostEqual(aggregate_scores(a,values)[1],1)
        self.assertAlmostEqual(aggregate_scores(b,values)[1],1+8*b[-1][3])
        self.assertAlmostEqual(aggregate_scores(b[::-1],values)[0],11/3)
        self.assertEqual(aggregate_scores(b,{a[0][2]:1}),(None,None))
        for bad in (None,np.nan,np.inf):
            self.assertEqual(aggregate_scores(b,{**values,b[-1][2]:bad}),(None,None))

    def test_stitch(self):
        for n,w in [(19,510),(1745,510),(1745,1022),(5999,1022)]:
            h=np.stack((np.arange(n),np.ones(n)),axis=1).astype("float32")
            parts=[(a,b,h[a:b]) for a,b in aligned_windows(n,w)]
            got=stitch(n,w,parts)
            np.testing.assert_allclose(got,h,rtol=3e-7)
            if n<=w:
                np.testing.assert_array_equal(got,h)
            self.assertEqual(got[-1,0],h[-1,0])
        for parts in ([],[(0,2,[[1.]])],[(0,2,[[1.],[np.nan]])],
                      [(0,2,[[1.],[2.]]),(0,2,[[1.],[2.]])],[(1,3,[[1.],[2.]])]):
            with self.assertRaises(ValueError):
                stitch(2,510,parts)

    def test_invalid_union_is_not_completion(self):
        r=row("A"*800+"C"*400+"G"*545)
        a,b,c=split_plan(r["sequence"],1022)
        raw=dict(native={},scores={a[2]:10.,c[2]:20.},features={r["sequence_id"]:{
            "pooled_feature_1022":{"keys":[a[2],c[2]],"score":21.}}})
        report=summarize("TmProt",r,raw,"scope","degC","test")
        for method in METHODS["TmProt"][1:]:
            v=report[method]
            self.assertEqual((v["coverage"],v["n_ok"],v["score"]),(1,2,None))
            self.assertNotEqual(v["status"],"ok")

    def test_too_long_still_predicted(self):
        r=row("A"*6000)
        k=fragment_id("A"*1022)
        raw=dict(native={},scores={k:40.},features={r["sequence_id"]:{
            "pooled_feature_1022":{"keys":[k],"score":40.01,"api_prefix":40.02}}})
        data=summarize("TmProt",r,raw,"scope","degC","test")
        self.assertEqual(data["native"]["status"],"cli_length_limit")
        self.assertIsNone(data["native"]["score"])
        self.assertEqual(data["api_prefix_1022"]["input_length"],1022)
        for m in METHODS["TmProt"][1:]:
            self.assertEqual(data[m]["covered_residues"],6000)
            self.assertEqual(data[m]["status"],"ok")

    def test_folds(self):
        z=[-10,0,0,1,1]
        self.assertAlmostEqual(five_fold_probability(z),np.mean([1/(1+np.exp(-x)) for x in z]))
        self.assertNotAlmostEqual(five_fold_probability(z),1/(1+np.exp(-np.mean(z))))
        for invalid in ([1]*4,[1]*6,[1,1,1,1,np.nan]):
            with self.assertRaises(ValueError):
                five_fold_probability(invalid)


class CacheAndMetrics(unittest.TestCase):
    def test_scope_and_resume(self):
        cfg=dict(version="v1",assets={"file":"a"},threads=1,batch_size=1)
        other={**cfg,"assets":{"file":"b"}}
        scope=scope_for("TmProt",cfg)
        self.assertNotEqual(scope,scope_for("TmProt",other))
        self.assertEqual(len(set(parent_key(scope,"sid",m) for m in METHODS["NetSolP"])),5)
        pool={"union":[row("A"*511),row("A"*510)]}
        ids=[r["sequence_id"] for r in pool["union"]]
        def dispatch(model,profile,scope,rows,workspace):
            return dict(native={k:10.+i for i,k in enumerate(ids)},scores={},features={}),{},"test"
        with TemporaryDirectory(dir=P1) as tmp,patch("enzyme_miner.enzymind_longseq.dispatch",side_effect=dispatch) as fn:
            def run(config,order,methods):
                return predict_p1(pool,order,{"TmProt":config},Path(tmp),longseq_methods=methods)["TmProt"]
            first=run(cfg,ids,["native"])
            replay=run(cfg,ids[::-1],METHODS["TmProt"])
            for sid in ids:
                self.assertEqual(replay[sid]["native"]["source"],"exact_cache")
                self.assertEqual(replay[sid]["score_mean_1022"]["score"],first[sid]["native"]["score"])
            self.assertEqual(fn.call_count,1)
            run(other,ids,["native"])
            self.assertEqual(fn.call_count,2)
            self.assertEqual(pool["union"][0],row("A"*511))

    def test_corrupt_cache(self):
        r=row("AG"*514)
        key=fragment_id("AG"*511)
        features={r["sequence_id"]:{"pooled_feature_1022":{"score":14.,"keys":[key]}}}
        raw={"native":{},"scores":{key:15.},"features":features}
        name="pooled_feature_1022"
        value=summarize("TmProt",r,raw,"scope","degC","test")[name]
        def check(v):
            return valid_cached(v,"scope",r,name,"degC")
        self.assertTrue(check(value))
        for changes in (dict(score=None),dict(score=float("inf")),dict(n_ok=0),dict(coverage=.98),
                        dict(key="unrelated"),dict(covered_residues=1022),dict(unit="probability")):
            self.assertFalse(check({**value,**changes}))

    def test_reason_shown_in_prediction_cell_only(self):
        from tools.enzymind_longseq_results import display_score
        missing=dict(status="cli_nonstandard_residue",score=None)
        self.assertIn("第 64 位为 X",display_score(missing,"64"))
        self.assertIsNone(missing["score"])
        self.assertEqual(display_score(dict(status="ok",score=0.)),0.)
        self.assertIn("2,000",display_score(dict(status="cli_length_limit",score=None)))

    def test_common_proteins_only(self):
        from tools.enzymind_longseq_results import metrics
        cases=[{"sequence_id":str(i),"label":float(i)} for i in range(3)]
        data={r["sequence_id"]:{m:dict(status="ok",score=1.) for m in METHODS["TmProt"]} for r in cases}
        data["0"]["native"]=dict(status="missing",score=None)
        data["2"]["pooled_feature_1022"]=dict(status="missing",score=None)
        v=metrics("TmProt",cases,data)
        self.assertEqual([r["n"] for r in v.values()],[1]*4)
        self.assertEqual(v["score_overlap_1022"]["pair"]["n"],2)
        self.assertEqual(v["native"]["mae"],0)
        self.assertEqual(v["score_overlap_1022"]["success"],3)
        self.assertEqual(v["native"]["success"],2)
        with self.assertRaises(ValueError):
            metrics("TmProt",cases+cases,data)

    def test_pairs(self):
        self.assertEqual(evaluate("NetSolP",[],[],[]),{"n":0})
        a=evaluate("NetSolP",[1],[.5],[1])
        self.assertNotIn("auroc",a)
        self.assertNotIn("ap",a)
        self.assertEqual(a["brier"],.25)
        b=evaluate("NetSolP",[0,1],[.25,.75],[.5,.5])
        self.assertEqual((b["auroc"],b["ap"],b["delta"]),(1,1,-.1875))
        self.assertEqual(b["ci"],[-.1875]*2)
        self.assertIsNone(evaluate("TmProt",[1,2],[3,3],[0,0])["scc"])
        t=evaluate("TmProt",[10,15],[9,16],[8,17])
        self.assertAlmostEqual(t["scc"],1)
        self.assertEqual((t["mae"],t["rmse"],t["delta"]),(1,1,-1))
        for y,p in [([0],[np.nan]),([0],[2]),([2],[.5]),([1,0],[.5])]:
            with self.assertRaises(ValueError):
                evaluate("NetSolP",y,p,[1])


if __name__=="__main__":
    unittest.main()
