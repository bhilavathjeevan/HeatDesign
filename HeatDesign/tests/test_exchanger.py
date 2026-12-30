import json,unittest
from pathlib import Path
from src.exchanger import Basis,evaluate,shell_one_pass_effectiveness,lmtd

class HeatTests(unittest.TestCase):
    def setUp(self):
        cfg=json.loads((Path(__file__).resolve().parents[1]/"config.json").read_text())
        self.b=Basis(**{k:cfg[k] for k in Basis.__dataclass_fields__})
    def test_energy_balance(self):
        r=evaluate(self.b,32,6,.016); b=self.b
        self.assertAlmostEqual(r["duty_kw"],b.hot_mass_flow_kg_s*b.water_cp_j_kg_k*(b.hot_inlet_c-r["hot_outlet_c"])/1000)
        self.assertAlmostEqual(r["duty_kw"],b.cold_mass_flow_kg_s*b.water_cp_j_kg_k*(r["cold_outlet_c"]-b.cold_inlet_c)/1000)
        self.assertGreater(r["effective_lmtd_factor"],0)
        self.assertLessEqual(r["effective_lmtd_factor"],1.00001)
    def test_larger_length_increases_duty_and_pressure_drop(self):
        a=evaluate(self.b,24,3,.016); b=evaluate(self.b,24,5,.016)
        self.assertGreater(b["duty_kw"],a["duty_kw"])
        self.assertGreater(b["tube_pressure_drop_kpa"],a["tube_pressure_drop_kpa"])
    def test_limits(self):
        self.assertAlmostEqual(lmtd(20,20),20)
        self.assertGreater(shell_one_pass_effectiveness(.8,.9),shell_one_pass_effectiveness(.3,.9))
        with self.assertRaises(ValueError):evaluate(self.b,15,3,.016)
    def test_effectiveness_bound(self):
        r=evaluate(self.b,32,6,.016)
        self.assertGreater(r["effectiveness"],0); self.assertLess(r["effectiveness"],1)

if __name__=="__main__":unittest.main()
