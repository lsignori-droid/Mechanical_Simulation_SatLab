"""Case configuration: defaults, YAML loading and dotted-key overrides.

Units are SI except where the key name says otherwise (_deg, _km, _degps).
"""
from __future__ import annotations

import copy
from pathlib import Path

MATERIAL_DENSITY = {"Al6061": 2700.0, "Ti6Al4V": 4430.0, "steel": 7850.0, "CFRP": 1550.0}
MATERIAL_E = {"Al6061": 68.9e9, "Ti6Al4V": 113.8e9, "steel": 200e9, "CFRP": 70e9}
MATERIAL_YIELD = {"Al6061": 276e6, "Ti6Al4V": 880e6, "steel": 350e6, "CFRP": 600e6}

DEFAULTS: dict = {
    "orbit": {"alt_km": 550.0, "inc_deg": 51.6, "raan_deg": 0.0, "u0_deg": 0.0},
    # cm_offset_m: center of the bus box (= its CM, uniform box) in frame B
    "bus": {"mass_kg": 2.4, "dims_m": [0.10, 0.10, 0.227], "cm_offset_m": [0.0, 0.0, 0.0]},
    "pantograph": {
        "stages": 12,
        "link_len_m": 0.09,
        "link_w_m": 0.006,          # in-plane width
        "link_t_m": 0.0015,         # out-of-plane thickness
        "material": "Al6061",
        "pin_mass_kg": 0.0005,      # lumped into the links
        "pin_d_m": 0.002,
        "alpha_stow_deg": 85.0,     # link angle from the extension axis when stowed
        "alpha_final_deg": 10.0,
        "mount_offset_m": [0.0, 0.0],   # x, y offset of the pantograph axis from bus center
        "mount_tilt_deg": [0.0, 0.0],   # misalignment about bus x, y
        "mount": "flush",           # flush: stowed top is level with the +Z face; custom: root at mount_z_m
        "mount_z_m": 0.0,
        "plane_yaw_deg": 0.0,       # 0: scissor plane is bus x-z; 90: bus y-z (a side face)
        "drag_area": "box",         # box: solid bounding box; links: face-on width = 2 link widths / cos(alpha)
    },
    "geometry": {"type": "pantograph"},          # pantograph | slide
    "slide": {"lower_kg": 2.0, "cap_kg": 0.40, "cap_h_m": 0.03, "plate_kg": 0.15,
              "plate_dims_m": [0.01, 0.10, 0.20], "plate_inside_envelope": True,
              "stroke_m": 0.18, "plate_moves": True},
    "masses": {"tip_kg": 0.30, "tip_size_m": 0.04, "tip_dims_m": None, "tip_offset_m": [0.0, 0.0, 0.0],
               # tip crossbar (v0.5, from gg_sim.py): the tip mass split into two halves at +/- tip_spread_m
               # along body tip_spread_axis; gives the two transverse moments different values (yaw stiffness)
               "tip_spread_m": 0.0, "tip_spread_axis": "x",
               "base_kg": 0.0, "base_position": "root"},
    "deploy": {"enabled": False, "mode": "prescribed", "t_start_s": 0.0, "duration_s": 60.0},
    "initial": {"euler321_deg": [0.0, 0.0, 0.0], "rates_rel_lvlh_degps": [0.0, 0.0, 0.0]},
    "torques": {"gravity_gradient": True, "aero": False, "magnetic": False, "srp": False},
    "environment": {"density_case": "nominal", "cd": 2.2, "corotation": True,
                    # 0.01 A m^2 = the proposed residual-dipole requirement (XY-1 used the same). Flight
                    # values without a requirement were 0.07-0.31 (SNAP-1, RAX-1, O/OREOS): diagnostic B10.
                    "residual_dipole_Am2": [0.01, 0.0, 0.0],
                    "field_model": "igrf", "field_epoch": "2027-01-01",
                    "dipole_tilt_deg": 9.21, "dipole_lon_deg": -72.76, "dipole_moment_Am2": 7.690e22,
                    "field_table_step_s": 10.0,   # field tabulated along the orbit every N s (0 = evaluate directly)
                    # solar radiation pressure (v0.5): flat-plate reflectivities of every box face (assumed,
                    # from gg_sim.py), Sun from field_epoch + t unless sun_lambda_deg fixes it, cylindrical shadow
                    "srp_specular": 0.6, "srp_diffuse": 0.2, "sun_lambda_deg": None, "srp_eclipse": True},
    "control": {"type": "none", "m_max_Am2": 0.2, "kp_orbit_mult": 2.0, "kd_orbit_mult": 4.0,
                "target": "boom_up", "target_yaw_deg": 0.0, "law": "full", "t_on_s": 0.0,
                "dipole_comp_Am2": [0.0, 0.0, 0.0],   # residual-dipole estimate the controller cancels
                # control.type "viscous" (v0.5, from gg_sim.py): idealized passive damper, torque
                # -c (w - w_LVLH); a placeholder for a real damper (hysteresis rods, fluid ring)
                "damping_Nms": 1.0e-3},
    # required_end: which end must point up for pointing compliance. auto = the controller's target
    # (boom_up -> tip zenith, boom_down -> tip nadir), or either end when there is no controller.
    "outcomes": {"theta_req_deg": 10.0, "p_req": 0.95, "eval_delay_orbits": 1.0, "required_end": "auto"},
    "run": {"orbits": 20.0, "rtol": 1e-10, "atol": 1e-12, "max_step_s": 60.0, "output_step_s": 30.0, "method": "DOP853"},
    "flex": {"enabled": False, "mode": "dynamic", "n_modes": 12, "f_max_hz": None, "damping_ratio": 0.005,
             "elements_per_half_link": 2, "pin_E_Pa": 200e9, "joint_k_trans_Npm": None, "joint_k_rock_Nmprad": None,
             "joint_fit_factor": 1.0, "actuator_k_Npm": 1.0e6, "pin_clearance_m": 50e-6,
             "init_eta": None, "init_eta_dot": None},
    "packaging": {"allocated_box_m": [0.098, 0.098, 0.10], "clearance_m": 0.0005,
                  "cg_limits_m": [0.02, 0.02, 0.045], "max_mass_kg": 4.0},
    "structures": {"design_tip_load_N": None, "ground_factor": 1.5, "fos": 2.0, "buckling_K": 1.0,
                   "buckling_margin": 2.0, "EI_eq_Nm2": None, "launch_g": 20.0,
                   "min_link_t_m": 0.0008, "min_pin_d_m": 0.0015, "fe_modes": True},
}


def _merge(base: dict, new: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (new or {}).items():
        if k not in out:
            raise KeyError(f"unknown config key: {k}")
        if isinstance(out[k], dict) and isinstance(v, dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def set_dotted(cfg: dict, key: str, value) -> None:
    parts = key.split(".")
    d = cfg
    for p in parts[:-1]:
        if p not in d:
            raise KeyError(f"unknown config key: {key}")
        d = d[p]
    if parts[-1] not in d:
        raise KeyError(f"unknown config key: {key}")
    d[parts[-1]] = value


def load(path: str | Path | None = None, overrides: dict | None = None) -> dict:
    cfg = copy.deepcopy(DEFAULTS)
    if path is not None:
        import yaml
        with open(path) as fh:
            cfg = _merge(cfg, yaml.safe_load(fh) or {})
    for k, v in (overrides or {}).items():
        set_dotted(cfg, k, v)
    _validate(cfg)
    return cfg


def parse_set(items: list[str]) -> dict:
    """Parse ["a.b=1", "c.d=[1,2]"] into a dict, YAML-typing the values."""
    import yaml
    out = {}
    for it in items or []:
        k, v = it.split("=", 1)
        out[k] = yaml.safe_load(v)
    return out


def _validate(cfg: dict) -> None:
    t = cfg["torques"]
    e = cfg["environment"]
    if e["srp_specular"] < 0 or e["srp_diffuse"] < 0 or e["srp_specular"] + e["srp_diffuse"] > 1.0 + 1e-12:
        raise ValueError("environment.srp_specular and srp_diffuse must be >= 0 and sum to at most 1")
    if cfg["geometry"]["type"] not in ("pantograph", "slide"):
        raise KeyError("geometry.type must be 'pantograph' or 'slide'")
    if cfg["geometry"]["type"] == "slide" and cfg["bus"]["mass_kg"] != DEFAULTS["bus"]["mass_kg"]:
        raise ValueError("geometry.type 'slide' takes its masses from slide.lower_kg, slide.cap_kg and "
                         "slide.plate_kg; bus.mass_kg is not used, so set slide.lower_kg instead")
    if cfg["control"]["type"] not in ("none", "magnetorquer_pd", "viscous"):
        raise KeyError("control.type must be 'none', 'magnetorquer_pd' or 'viscous'")
    m = cfg["masses"]
    if m["tip_spread_axis"] not in ("x", "y"):
        raise KeyError("masses.tip_spread_axis must be 'x' or 'y'")
    if m["tip_spread_m"] < 0:
        raise ValueError("masses.tip_spread_m must be >= 0")
    if m["tip_spread_m"] > 0 and cfg["geometry"]["type"] != "pantograph":
        raise NotImplementedError("masses.tip_spread_m is only modelled for geometry.type 'pantograph'")
    if m["tip_spread_m"] > 0 and cfg.get("flex", {}).get("enabled"):
        raise NotImplementedError("the flex model treats the tip as one body; set masses.tip_spread_m = 0")
    if cfg["environment"]["density_case"] not in ("low", "nominal", "high"):
        raise KeyError("environment.density_case must be low, nominal or high")
    if cfg["environment"]["field_model"] not in ("igrf", "dipole"):
        raise KeyError("environment.field_model must be 'igrf' or 'dipole'")
    c = cfg["control"]
    if c["target"] not in ("boom_up", "boom_down"):
        raise KeyError("control.target must be 'boom_up' or 'boom_down'")
    if c["law"] not in ("full", "boom_axis"):
        raise KeyError("control.law must be 'full' or 'boom_axis'")
    if len(c["dipole_comp_Am2"]) != 3 or len(cfg["environment"]["residual_dipole_Am2"]) != 3:
        raise ValueError("dipole vectors need 3 components (A m^2)")
    if cfg["outcomes"]["required_end"] not in ("auto", "zenith", "nadir", "either"):
        raise KeyError("outcomes.required_end must be auto, zenith, nadir or either")
    if cfg["deploy"]["enabled"] and not float(cfg["deploy"]["duration_s"]) > 0:
        raise ValueError("deploy.duration_s must be > 0 when deployment is enabled")
    if cfg["run"]["orbits"] <= 0 or cfg["run"]["output_step_s"] <= 0:
        raise ValueError("run.orbits and run.output_step_s must be > 0")
    fc = cfg["flex"]
    for k in ("init_eta", "init_eta_dot"):
        if fc[k] is not None and len(fc[k]) > int(fc["n_modes"]):
            raise ValueError(f"flex.{k} has {len(fc[k])} entries but flex.n_modes is {fc['n_modes']}")
    if cfg["deploy"]["enabled"] and cfg["deploy"]["mode"] != "prescribed":
        raise NotImplementedError(
            "deploy.mode must be 'prescribed'. Actuator-driven deployment needs the s-equation "
            "(Rev C eq. 15) and is deferred until prescribed deployment is verified.")
    if cfg["flex"]["mode"] not in ("dynamic", "quasi_static"):
        raise KeyError("flex.mode must be 'dynamic' or 'quasi_static'")
    if cfg["flex"]["enabled"] and cfg["deploy"]["enabled"]:
        raise NotImplementedError("flex: modes are computed for the deployed boom; run deployment with flex.enabled false")
    if cfg["flex"]["enabled"] and cfg["geometry"]["type"] != "pantograph":
        raise NotImplementedError("flex: only the pantograph geometry has a structural model")
    if cfg["masses"]["base_position"] not in ("root", "opposite_face"):
        raise NotImplementedError("masses.base_position: counter_boom is not implemented yet")
    if cfg["pantograph"]["material"] not in MATERIAL_DENSITY:
        raise KeyError(f"unknown material {cfg['pantograph']['material']}")
