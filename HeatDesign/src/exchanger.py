"""Preliminary 1 shell-pass / 2 tube-pass educational thermal-hydraulic model."""
from dataclasses import dataclass
import math

@dataclass(frozen=True)
class Basis:
    hot_inlet_c: float
    cold_inlet_c: float
    hot_mass_flow_kg_s: float
    cold_mass_flow_kg_s: float
    water_cp_j_kg_k: float
    hot_rho_kg_m3: float
    hot_mu_pa_s: float
    hot_k_w_m_k: float
    shell_h_w_m2_k: float
    wall_k_w_m_k: float
    tube_wall_thickness_m: float
    inside_fouling_m2_k_w: float
    outside_fouling_m2_k_w: float
    tube_minor_loss_k: float

    def __post_init__(self):
        if self.hot_inlet_c<=self.cold_inlet_c: raise ValueError("Hot inlet must exceed cold inlet")
        if any(getattr(self,k)<=0 for k in ["hot_mass_flow_kg_s","cold_mass_flow_kg_s",
            "water_cp_j_kg_k","hot_rho_kg_m3","hot_mu_pa_s","hot_k_w_m_k","shell_h_w_m2_k",
            "wall_k_w_m_k","tube_wall_thickness_m"]): raise ValueError("Physical inputs must be positive")
        if min(self.inside_fouling_m2_k_w,self.outside_fouling_m2_k_w,self.tube_minor_loss_k)<0:
            raise ValueError("Resistance and loss coefficients cannot be negative")

def shell_one_pass_effectiveness(ntu,cr):
    """Standard epsilon-NTU expression for one ideal mixed shell pass and even tube passes."""
    if ntu<=0 or not 0<=cr<=1: raise ValueError("Require positive NTU and 0<=Cr<=1")
    s=math.sqrt(1+cr*cr)
    # coth(x/2) = 1/tanh(x/2), stable for large NTU
    return 2/(1+cr+s/math.tanh(ntu*s/2))

def lmtd(delta1,delta2):
    if min(delta1,delta2)<=0: raise ValueError("Invalid temperature differences for LMTD")
    if abs(delta1-delta2)<1e-8: return (delta1+delta2)/2
    return (delta1-delta2)/math.log(delta1/delta2)

def evaluate(basis,total_tubes,length_m,inside_diameter_m):
    """Hot water flows in tubes; cold water flows on shell side. Constant properties.
    The value returned for shell-side h is assumed; no shell hydraulic calculation.
    """
    if int(total_tubes)!=total_tubes or total_tubes<2 or total_tubes%2:
        raise ValueError("Use a positive even tube count for two passes")
    if length_m<=0 or inside_diameter_m<=0: raise ValueError("Invalid tube geometry")
    n=int(total_tubes); L=float(length_m); di=float(inside_diameter_m); do=di+2*basis.tube_wall_thickness_m
    area_flow=(n/2)*math.pi*di**2/4
    velocity=basis.hot_mass_flow_kg_s/(basis.hot_rho_kg_m3*area_flow)
    re=basis.hot_rho_kg_m3*velocity*di/basis.hot_mu_pa_s
    pr=basis.water_cp_j_kg_k*basis.hot_mu_pa_s/basis.hot_k_w_m_k
    # Gnielinski convective correlation with smooth-pipe Darcy friction factor.
    # Limit use to its turbulent-flow range, and long passages (conservative L/D >= 60).
    if not (3000<=re<=5e6 and .5<=pr<=2000 and L/di>=60):
        raise ValueError("Outside chosen Gnielinski applicability range")
    f=(.79*math.log(re)-1.64)**-2
    nu=(f/8)*(re-1000)*pr/(1+12.7*math.sqrt(f/8)*(pr**(2/3)-1))
    hi=nu*basis.hot_k_w_m_k/di
    resistance=1/basis.shell_h_w_m2_k+basis.outside_fouling_m2_k_w+do*math.log(do/di)/(2*basis.wall_k_w_m_k)+do/di*(1/hi+basis.inside_fouling_m2_k_w)
    u=1/resistance
    area=n*math.pi*do*L
    ch=basis.hot_mass_flow_kg_s*basis.water_cp_j_kg_k
    cc=basis.cold_mass_flow_kg_s*basis.water_cp_j_kg_k
    cmin=min(ch,cc); cr=cmin/max(ch,cc)
    ntu=u*area/cmin
    effectiveness=shell_one_pass_effectiveness(ntu,cr)
    q=effectiveness*cmin*(basis.hot_inlet_c-basis.cold_inlet_c)
    hot_out=basis.hot_inlet_c-q/ch; cold_out=basis.cold_inlet_c+q/cc
    dp=(f*(2*L)/di+basis.tube_minor_loss_k)*basis.hot_rho_kg_m3*velocity**2/2
    cf_lmtd=lmtd(basis.hot_inlet_c-cold_out,hot_out-basis.cold_inlet_c)
    correction=q/(u*area*cf_lmtd)
    return {"total_tubes":n,"tube_length_m":L,"tube_id_m":di,"tube_od_m":do,
        "outer_area_m2":area,"tube_velocity_m_s":velocity,"reynolds":re,"prandtl":pr,"nusselt":nu,
        "tube_friction_factor":f,"tube_h_w_m2_k":hi,"overall_u_o_w_m2_k":u,"ntu":ntu,
        "effectiveness":effectiveness,"duty_kw":q/1000,
        "hot_outlet_c":hot_out,"cold_outlet_c":cold_out,
        "tube_pressure_drop_kpa":dp/1000,"counterflow_lmtd_k":cf_lmtd,"effective_lmtd_factor":correction}
