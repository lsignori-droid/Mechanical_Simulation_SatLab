# Fusion model from the sim

`fusion/GGSimBoom` is a Fusion script that builds the boom model from a ggsim config, updates it when
the config changes, and measures its mass properties so the CAD and the sim can be checked against
each other.

```
config/side_pocket.yaml --ggsim export-cad--> cad/cad_params.json --GGSimBoom (Fusion)--> model
                                                                                        |
           ggsim compare-cad cad/cad_massprops.json <-- cad/cad_massprops.json <---------+
```

## One-time setup

1. In Fusion: Utilities > Add-Ins > Scripts and Add-Ins (Shift+S).
2. Click the **+** next to "My Scripts", choose "Script or add-in from device", and pick this folder
   (`fusion/GGSimBoom` inside the repo). Keep it inside the repo: the script loads
   `src/ggsim/cadgeom.py` from there, so the CAD uses the sim's own kinematics.

## Each time the design changes

```bash
ggsim export-cad config/side_pocket.yaml          # writes cad/cad_params.json
```

Then in Fusion run **GGSimBoom** and pick `cad/cad_params.json`. The boom needs a **Hybrid** design
(several internal components); if the open design is a Part or Assembly design, the script builds in a
new Hybrid design instead and says so. It asks which pose to leave the boom
in (stowed, deployed, or any link angle). It then:

- writes the sim values into User Parameters (`stages`, `link_len`, `link_w`, `link_t`, `pin_d`,
  `alpha_stow`, `alpha_final`, `bus_*`, `tip_*`, masses). If someone changed one of these in Fusion,
  it lists the changes and asks before overwriting: **the sim owns these numbers**. Put your own
  parameters under other names.
- builds the components on the first run, and updates the same ones on later runs (it finds them by
  a `ggsim` attribute, so renaming is fine). Anything else in the design is left alone.
- measures every top-level component at the stowed and deployed angles, writes
  `cad/cad_massprops.json`, and shows the comparison with the sim.

```bash
ggsim compare-cad cad/cad_massprops.json                                   # vs the params it was built from
ggsim compare-cad cad/cad_massprops.json --config config/side_pocket.yaml  # vs the current config
```

## What gets built

| Component | What it is | Driven by |
|---|---|---|
| GG Bus (placeholder) | solid box, density set so mass = `bus.mass_kg` | `bus_x/y/z`, `bus.cm_offset_m` |
| GG Top section (placeholder) | solid box, density set so mass = `masses.tip_kg` | `tip_x/y/z`, pose |
| GG Link:n (2N top-level instances) | slot with round ends, pin to pin `link_len`, three `pin_d` holes, `link_t` thick, sim material density, placed at the mount (`root`, `plane_yaw_deg`, `mount_tilt_deg`) | `link_len`, `link_w`, `link_t`, `pin_d`, pose |
| GG Pin:n (3N + 2 top-level instances) | plain pin through both layers, density set so each = `pin_mass_kg` | `pin_d`, `link_t`, pose |
| GG Reference | sketches only, no mass: side-pocket keep-out (stowed scissor + clearance) and the stowed envelope | |

Fusion world = ggsim frame B: origin at the bus geometric center, +Z out of the boom face. If your
Fusion is set to "Y up", the model lies on its side; that is only the view.

Link and pin parts are single components used many times, so editing the link sketch (real link ends,
lightening holes) changes all 2N links at once. The pose is set by the script from the sim's
kinematics (not by joints: a 12-stage closed scissor is a poor fit for Fusion's joint solver); rerun
the script to change the pose. Links and pins are top-level parts and are re-created at their positions
on every run: Fusion's API placed parts nested inside another component unreliably (measured in one
place, drawn in another). So put changes in the GG Link or GG Pin part, not on one instance, and do not
add joints to individual links. Every run checks that each part's center of mass is where the sim puts
it and warns if anything is more than 0.5 mm off; `cad/ggsim_debug.json` has the details.

## Expected differences

With the placeholders as built, the comparison should pass (mass within 2%, CM within 1 mm, inertia
within 3% of the largest moment). Known small differences: the CAD links have round ends and pin
holes while the sim treats each link as a plain `link_len x link_w x link_t` bar.

Once the team replaces placeholders with real parts (bus structure, spring, release, washers), the
comparison stops passing. That is the point: it shows how far the sim's mass model is from the
hardware, group by group, and new parts show up as `other`. Feed the CAD numbers back into the config
(`bus.mass_kg`, `bus.cm_offset_m`, `masses.tip_kg`, `pantograph.pin_mass_kg`) when they are better
than the assumed values.

## Tests

- `tests/test_cad_export.py`: the CAD kinematics (`cadgeom`) match `Pantograph` and `MassModel`, and
  compare-cad passes a matching model and flags a wrong mass or CM.
- `tests/test_fusion_script_mock.py`: runs this script against `tests/fusion_mock`, a stand-in for
  Fusion's `adsk` API with analytic mass properties: build, measure, round trip, update to a new
  stage count, and declining the overwrite. It checks the script's logic and frames, not that every
  call matches Fusion's real API; if the first real run stops, the message box shows the traceback.

## Limits

- Pantograph geometry only (`geometry.type: pantograph`), single-body tip (`masses.tip_spread_m: 0`).
- `masses.base_kg` is a point mass in the sim with no CAD body; it shows up as missing.
- The pocket is drawn as a keep-out, not cut from the bus, so the placeholder bus matches the sim's
  uniform box.
