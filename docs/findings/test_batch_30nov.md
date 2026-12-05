# Test batch, 30 Nov 2026: physics vs literature, usability

> Copied from the project notes on 1 Dec 2026. Run on the **20-stage** design. The physics checks test the
> models, so they still hold for 10 stages; the latch and pointing numbers are for 20 stages.

## Physics against published behaviour
| ID | Check | Expected (source) | Pass if |
|---|---|---|---|
| P1 | Free libration of the deployed prototype, no control | pitch at sqrt(3) n (1.73 per orbit), roll at 2 n for a slender boom (classical GG result; TARGIT 10 m tether: 1.66 cycles/orbit) | within 5% of the inertia-corrected closed form |
| P2 | Detumble time | 1.5U, 0.07 A m2/axis, 30 deg/s: median 1.54 h, 27% not done in 2 h (arXiv 2407.02724). Ours has 3x the dipole and 1/3 the rate | 10 deg/s case finishes within 1-3 orbits |
| P3 | B-dot residual rate | B-dot settles near 2n about the orbit normal (Avanzini and Giulietti) | stowed craft settles at 1.5-2.5 n |
| P4 | B-dot gain scaling | time ~ 1/k until torquers saturate | gain 0.5 -> 1 -> 2 roughly halves the time |
| P5 | Latch speed | tether/boom deployments recommended at or below 1 cm/s (Boisvert, TARGIT) | flag if the design exceeds it |
| P6 | Deploy speed profile | constant-force spring on a pantograph: drive ~ cos(alpha) grows as it opens, so speed rises to the latch | speed monotonic until the latch |
| P7 | Deploy time scaling | frictionless: T ~ sqrt(Meff / F) | 2x force -> T / 1.414 within 1% |
| P8 | Pointing after capture | passive GG with damping 10-20 deg (Kentucky thesis); ours uses active magnetorquers, 10 deg requirement | tilt stays under 10 deg over 6 orbits after capture |
| P9 | Boom solar, wandering yaw | flat plate lit on one side, random yaw: mean of max(0, cos) about 1/pi per side over the turn; times sunlit fraction | simulated average within 20% of the estimate |
| P10 | Eclipse fraction at 550 km, beta 0 | 1/2 + asin(R/r)/pi ... shadow half-angle asin(R/r): about 37% | within 1% |

## Usability (task walkthroughs, Nielsen heuristics)
| ID | Task / heuristic | Pass if |
|---|---|---|
| U1 | 5-second test: does it work? (visibility of system status) | verdict banner and its reason visible without scrolling at 1440x900 and 390x844 |
| U2 | Find why it fails (match to the real world, recognition) | from the banner, the explaining chart is one click or in view; each chart answers its question |
| U3 | Change the spring and see the result (feedback) | busy indicator shows at once; new verdict in under 5 s |
| U4 | Jump to the latch and read speed vs limit | possible with 2 clicks; HUD shows "over limit" |
| U5 | Phone layout | no horizontal scroll; tap targets >= 44 px; HUD does not hide the boom or labels |
| U6 | Consistency: the same quantity agrees everywhere | friction share, extension, latch time, power agree across HUD, charts, verdicts, Present |
| U7 | Accessibility | text contrast >= 4.5:1 in both themes; everything works from the keyboard; focus visible |
| U8 | Replay: find detumble time, capture time, peak spin | answers visible above the strips; strips readable on a phone |
| U9 | Error prevention: bad inputs | negative or empty spring, mu > 1, stow angle > limit give a clear message, no crash |
| U10 | Speed | first verdict on load under 10 s; playback at 30+ fps |

## Results (30 Nov)

### Physics: 9 of 10 match the literature; P5 confirms the known latch problem
- P1 pass. Free libration, no control: pitch 1.732 cycles per orbit vs 1.726 closed form (0.3%); roll 1.997 vs 1.996.
- P2 pass. Detumble from 10 deg/s takes 94 min (about 1 orbit); Monte Carlo median 148 min. Literature: median 1.54 h for 1.5U, 0.07 A m2, 30 deg/s.
- P3 pass. After B-dot the stowed craft settles at 2.09 n, against the expected 2 n.
- P4 pass. Gain x0.5 / x1 / x2 gives 188 / 94 / 52 min; it levels off at x4 to x8 (43-47 min) as the torquers saturate.
- P5 fail, as already known. The latch is reached at 4.5 cm/s; the recommendation is 1 cm/s or less, and the Lab's own limit for the PTFE pins is 0.82 cm/s.
- P6 pass. Speed rises monotonically all the way to the latch.
- P7 pass. Doubling the force cuts the frictionless deploy time by 1.41421 (exactly sqrt 2).
- P8 pass, with a finding. Over 7 orbits after capture the tilt peaks at 9.3 deg (3.0 deg rms). The spin about the boom does not die out: 0.67 deg/s after 7 orbits.
- P9 pass. Boom solar is 84-91% of the flat-plate, random-yaw estimate; the gap matches the body's shading (about 8%).
- P10 pass. Eclipse fraction at 550 km, beta 0: 0.3715, identical to the closed form.

### Usability findings
1. Phone: the verdict banner sat 2966 px down the page, below the 3D view and the controls. Desktop was fine (bottom at 247 px).
2. Bad inputs were accepted silently:
   - a negative or empty spring was ignored with no message, while the field kept showing it;
   - a negative top mass was accepted;
   - a stow angle of 95 deg and mu = 2 ran without any warning.
3. The banner's reasons did not link to the chart that explains them.
4. Two different "friction share" peaks were shown: 80% (Jump to "Most friction" and the HUD, measured during the motion) and 62% (the ECSS note).
5. Tap targets on the phone were under 44 px: view checkboxes 13 px, jump chips 22 px, speed buttons 27 px, tabs 33 px.
6. Phone: the HUD covered 16% of the 3D view and overlapped 2 labels.
7. Contrast below WCAG AA 4.5:1:
   - Lab note and subtitle text 4.13:1;
   - white on the green chip 4.19:1;
   - Replay help text 3.64:1 (light) and 4.32:1 (dark).
8. All checks took 16.5 s to finish (the first verdict comes at 2.8 s). Until then, Motorization and Restart showed "...".
9. Replay on a phone: strip labels were cut off, event labels overlapped the tilt label, and the top tick label was hidden.
10. Not judged: playback ran at 7 fps in the headless software renderer, which says nothing about a real device.

## Fixes (30 Nov)
| Finding | Fix | Retest |
|---|---|---|
| 1 Phone verdict buried | Verdict banner repeated above the 3D view on narrow screens | top at 269 px (was 2966) |
| 2 Bad inputs silent | Quick panel: message under the controls, bad value reverted (spring > 0, μ 0-1, stow between deployed angle and 90°, warning past the link-contact limit, masses >= 0). Design form: refuses negative sizes, masses, forces and μ > 1, names the field | all five bad inputs rejected with a message, no errors |
| 3 Banner not linked to charts | "Why: ..." buttons in the banner scroll to and highlight the chart that explains it | 3 links on the default design |
| 4 Two friction shares | Labelled: the Motorization check uses slow-motion friction (no inertia), the spring-vs-friction chart uses friction while moving | wording only; both numbers are right for their definition |
| 5 Small tap targets | 44 px minimum for buttons, tabs, jump chips, selects and view toggles on phones and touch screens | only the bare checkbox squares (22 px) are under 44; their 44 px rows are the tap target |
| 6 HUD over the view on phones | Phone HUD trimmed to phase, time, extension and speed; labels off by default | 9% of the view (was 16%), no overlap |
| 7 Contrast | Muted text, green and amber chips, Replay help text darkened (light) or lightened (dark) | 5.2, 5.15, 5.05, 5.4 / 5.7 : 1 |
| 8 Slow checks | Pending rows now say what is being worked out and roughly how long | 18 s on a 2-core test machine; not sped up |
| 9 Replay labels on phones | Short strip labels under 640 px, event labels in boxes at the bottom strip, tick labels right-aligned | readable at 390 px |
| P8 Spin about the boom never dies | Prototype config: control.kd_boom_axis_mult 0.1 | peak 8.6 -> 2.0 deg/s, 0.04 deg/s at the end; capture 0.55 -> 0.87 orbits after latching; Monte Carlo 16/16 captured, 0.48-1.91 orbits |

## Not fixed
- P5 latch speed: a hardware design issue, not a simulation fault. Options are in the Lab: weaker spring, softer latch (lower stop stiffness), stiffer pins (PEEK, steel), smaller gap between caps.
- Finding 8, check time: not sped up. The checks run in background workers (one per core minus one, up to 6). A laptop should be several times faster than the 2-core test machine. Not measured on a real device.
- Finding 10, frame rate: needs a check on a real device.
- Reliability Monte Carlo files came from the old controller. Being rerun for the 10-stage design on 1 Dec.
- Bare checkbox squares stay 22 px; their rows are 44 px and act as the tap target.
