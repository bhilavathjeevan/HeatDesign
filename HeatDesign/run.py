from pathlib import Path
import base64,csv,json
import itertools
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from src.exchanger import Basis,evaluate

ROOT=Path(__file__).resolve().parent; OUT=ROOT/"outputs"
def image_tag(name):return "data:image/png;base64,"+base64.b64encode((OUT/name).read_bytes()).decode()

def main():
    OUT.mkdir(exist_ok=True)
    cfg=json.loads((ROOT/"config.json").read_text())
    basis=Basis(**{k:cfg[k] for k in Basis.__dataclass_fields__})
    def is_feasible(r):
        return (r["duty_kw"]>=cfg["required_duty_kw"] and
                r["tube_pressure_drop_kpa"]<=cfg["max_tube_pressure_drop_kpa"] and
                cfg["min_tube_velocity_m_s"]<=r["tube_velocity_m_s"]<=cfg["max_tube_velocity_m_s"])
    baseline=evaluate(basis,cfg["baseline_total_tubes"],cfg["baseline_length_m"],cfg["baseline_inside_diameter_m"])
    if not is_feasible(baseline): print("Warning: reference geometry is not feasible.")
    rows=[]; rejected=0
    for count,L,di in itertools.product(cfg["tube_counts"],cfg["lengths_m"],cfg["inside_diameters_m"]):
        try: r=evaluate(basis,count,L,di)
        except ValueError: rejected+=1; continue
        r["feasible"]=is_feasible(r); rows.append(r)
    feasible=[r for r in rows if r["feasible"]]
    if not feasible: raise RuntimeError("No feasible geometry on candidate grid")
    selected=min(feasible,key=lambda r:(r["outer_area_m2"],r["tube_pressure_drop_kpa"]))
    reduction=100*(baseline["outer_area_m2"]-selected["outer_area_m2"])/baseline["outer_area_m2"]
    summary={"model":"1 shell pass, 2 tube passes, effectiveness-NTU + tube hydraulics","basis":{k:cfg[k] for k in Basis.__dataclass_fields__},
        "required_duty_kw":cfg["required_duty_kw"],"max_tube_pressure_drop_kpa":cfg["max_tube_pressure_drop_kpa"],
        "baseline":baseline,"baseline_feasible":is_feasible(baseline),"selected":selected,
        "area_reduction_vs_baseline_pct":reduction,"candidate_count":len(rows),"outside_correlation_range":rejected,
        "feasible_count":len(feasible),"limits":"Screening-level calculation. Constant water properties, assumed shell coefficient, tube-side pressure drop only. No shell geometry, baffle optimization, vibration, mechanical design or cost model."}
    (OUT/"results.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    with (OUT/"geometry_sweep.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    # Simulated shell-side film coefficient sensitivity for the selected geometry.
    sensitivity=[]
    for hs in range(600,1201,50):
        b=Basis(**{**summary["basis"],"shell_h_w_m2_k":float(hs)})
        r=evaluate(b,selected["total_tubes"],selected["tube_length_m"],selected["tube_id_m"])
        sensitivity.append({"shell_h_w_m2_k":hs,"duty_kw":r["duty_kw"],"overall_u_o_w_m2_k":r["overall_u_o_w_m2_k"]})
    with (OUT/"shell_coefficient_sensitivity.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=sensitivity[0].keys());w.writeheader();w.writerows(sensitivity)
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False})
    fig,ax=plt.subplots(figsize=(8.0,5.6))
    fail=[r for r in rows if not r["feasible"]]
    ax.scatter([r["outer_area_m2"] for r in fail],[r["duty_kw"] for r in fail],s=12,color="#c3cdd2",label="Outside constraints",alpha=.7)
    ax.scatter([r["outer_area_m2"] for r in feasible],[r["duty_kw"] for r in feasible],s=16,color="#177d77",label="Feasible",alpha=.7)
    ax.scatter([baseline["outer_area_m2"]],[baseline["duty_kw"]],s=100,marker="D",color="#546173",label="Baseline")
    ax.scatter([selected["outer_area_m2"]],[selected["duty_kw"]],s=130,marker="*",color="#d58c35",label="Minimum area")
    ax.axhline(cfg["required_duty_kw"],color="#a15436",ls="--",label="Required duty")
    ax.set(xlabel="Outer heat-transfer area (m²)",ylabel="Predicted heat duty (kW)",title="Thermal performance and design feasibility")
    ax.grid(alpha=.17);ax.legend(fontsize=9);fig.tight_layout();fig.savefig(OUT/"design_space.png",dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5.6))
    for di in cfg["inside_diameters_m"]:
        group=[r for r in feasible if r["tube_id_m"]==di]
        ax.scatter([r["outer_area_m2"] for r in group],[r["tube_pressure_drop_kpa"] for r in group],s=23,alpha=.75,label=f'ID {di*1000:g} mm')
    ax.scatter([selected["outer_area_m2"]],[selected["tube_pressure_drop_kpa"]],s=150,marker="*",color="#d58c35",label="Selected")
    ax.axhline(cfg["max_tube_pressure_drop_kpa"],ls="--",color="#a15436",label="Pressure drop cap")
    ax.set(xlabel="Outer heat-transfer area (m²)",ylabel="Tube-side pressure drop (kPa)",title="Hydraulic trade-off among feasible designs")
    ax.grid(alpha=.17);ax.legend(fontsize=9);fig.tight_layout();fig.savefig(OUT/"hydraulic_tradeoff.png",dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4.8))
    ax.plot([r["shell_h_w_m2_k"] for r in sensitivity],[r["duty_kw"] for r in sensitivity],lw=2.5,color="#177d77",marker="o",ms=4)
    ax.axhline(cfg["required_duty_kw"],color="#a15436",ls="--",label="Required duty")
    ax.axvline(basis.shell_h_w_m2_k,color="#546173",ls=":",label="Assumed shell coefficient")
    ax.set(xlabel="Assumed shell-side film coefficient (W/m²·K)",ylabel="Predicted duty (kW)",title="Selected geometry: sensitivity to shell-side heat transfer")
    ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(OUT/"shell_sensitivity.png",dpi=160);plt.close(fig)
    def metric(t,v):return f'<div class="kpi"><small>{t}</small><strong>{v}</strong></div>'
    pairs=[("Tube count","total_tubes",""),("Tube length","tube_length_m","m"),("Tube ID","tube_id_m","m"),
           ("Outer area","outer_area_m2","m²"),("Heat duty","duty_kw","kW"),("Tube-side pressure drop","tube_pressure_drop_kpa","kPa"),
           ("Tube velocity","tube_velocity_m_s","m/s"),("Overall U (outer area)","overall_u_o_w_m2_k","W/m²·K"),
           ("Hot outlet temperature","hot_outlet_c","°C"),("Cold outlet temperature","cold_outlet_c","°C")]
    tb="".join(f'<tr><td>{name}</td><td>{baseline[key]:.4g} {unit}</td><td>{selected[key]:.4g} {unit}</td></tr>' for name,key,unit in pairs)
    html=f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HeatDesign exchanger study</title>
    <style>*{{box-sizing:border-box}}body{{margin:0;font:15px system-ui;background:#f3f6f4;color:#223d36}}header{{padding:30px 5vw;background:#214840;color:white}}header p{{color:#c1ded3;margin:7px 0 0}}main{{max-width:1110px;margin:auto;padding:24px}}h1,h2,p{{margin:0}}.note{{color:#667a70;font-size:13px;margin:12px 0}}.kpis{{display:grid;grid-template-columns:repeat(4,1fr);gap:12px}}.kpi,section{{border:1px solid #d9e5dd;border-radius:12px;padding:18px;background:white}}.kpi small{{color:#667a70;display:block}}.kpi strong{{font-size:27px;display:block;margin-top:7px}}section{{margin-top:16px}}h2{{font-size:18px;margin-bottom:14px}}.figs{{display:grid;grid-template-columns:1fr 1fr;gap:14px}}img{{width:100%;height:auto}}table{{border-collapse:collapse;width:100%}}th,td{{text-align:left;padding:9px;border-bottom:1px solid #e1e9e4}}@media(max-width:760px){{.kpis{{grid-template-columns:repeat(2,1fr)}}.figs{{grid-template-columns:1fr}}main{{padding:13px}}}}</style>
    <header><h1>HeatDesign</h1><p>1 shell-pass, 2 tube-pass exchanger • computational screening</p></header><main>
    <p class="note">Illustrative water-to-water case with constant properties and assumed shell-side film coefficient. Not a detailed mechanical or industrial equipment design.</p>
    <div class="kpis">{metric("Heat duty",f'{selected["duty_kw"]:.1f} kW')}{metric("Outer area",f'{selected["outer_area_m2"]:.2f} m²')}{metric("Tube-side pressure drop",f'{selected["tube_pressure_drop_kpa"]:.1f} kPa')}{metric("Area reduction",f'{reduction:.1f}%')}</div>
    <section><h2>Geometry and performance</h2><table><thead><tr><th>Parameter</th><th>Baseline</th><th>Selected</th></tr></thead><tbody>{tb}</tbody></table><p class="note">Selected by minimum outer area among {len(feasible)} feasible configurations, from {len(rows)} modelled candidates. Duty ≥ {cfg["required_duty_kw"]:.0f} kW; tube-side pressure drop ≤ {cfg["max_tube_pressure_drop_kpa"]:.0f} kPa; velocity {cfg["min_tube_velocity_m_s"]}–{cfg["max_tube_velocity_m_s"]} m/s.</p></section>
    <section class="figs"><div><h2>Design space</h2><img src="{image_tag("design_space.png")}" alt="Geometry sweep duty vs area"></div><div><h2>Hydraulic trade-off</h2><img src="{image_tag("hydraulic_tradeoff.png")}" alt="Tube pressure drop vs area"></div></section>
    <section><h2>Model sensitivity</h2><img style="max-width:760px;display:block;margin:auto" src="{image_tag("shell_sensitivity.png")}" alt="Sensitivity to assumed shell coefficient"><p class="note">The shell-side film coefficient is assumed rather than calculated. Its variation can materially affect feasibility. A rigorous next step is shell-side thermal and hydraulic rating using actual geometry.</p></section>
    </main></html>"""
    (OUT/"report.html").write_text(html,encoding="utf-8")
    print(json.dumps(summary,indent=2))
if __name__=="__main__":main()
