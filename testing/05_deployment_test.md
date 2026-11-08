# Test 5: flat deployment, filmed (validation)

**Why:** this is the only test that checks the deployment model as a whole. No flight data exists for a
CubeSat gravity-gradient boom, so this comparison is the validation evidence (NASA-STD-7009B "Validation").

**Rig:** the whole boom must float: with a spring of about 14 mN, links sliding on glass (friction about 0.2 on
0.86 kg) would need over 1 N and the boom would never move. An air hockey table works: base bar clamped at one
edge, links and top section floating on the air cushion (add thin PTFE or acetal skids under the links if they
catch the holes). A counterweight and pulley offload rig does not work at this spring force: pulley drag at JPL was 0.9-2.25 kg.
Mark the top section and pin B with high-contrast dots; film from above at 120-240 fps with a ruler in frame.
Check the cushion: a link set on the table with the air on should not drift; enter table_mu = 0 (or a measured small value).

**Record per run (5-10 runs):** deploy time from release to latch, top-section speed just before the latch
(from the last 5-10 frames), temperature, spring used. Fill `templates/deployment_runs.csv`.

**Compare:** `python testing/vv20_deployment.py --csv runs.csv` runs the Deployment Lab engine for each run with the
measured inputs (friction, spring curve) and reports, ASME V&V 20 style, the comparison error E = S - D against the
validation uncertainty U_val = sqrt(U_num^2 + U_input^2 + U_D^2). |E| <= U_val means the model agrees within what
the test can resolve; |E| >> U_val means a model error. It also back-fits the effective friction that would make
each run match, which is the best friction number for flight sizing.
