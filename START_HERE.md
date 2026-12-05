# Start here

You have picked up the gravity-gradient boom for the CMU 18-873 CubeSat. This page tells you what the project
is, where it stands, and where to go next. Reading it takes about 10 minutes.

## What this is

The CubeSat (2U, about 3.1 kg) carries a **scissor boom**: a stack of crossed links (a pantograph) with a
600 g top section on the end. In orbit a spring opens the boom to about 0.76 m. A long, thin spacecraft
in orbit tends to point its long axis at the Earth, so the boom keeps the spacecraft pointed with no
fuel and little power. This effect is called **gravity-gradient stabilization**. Small magnetic coils
(**magnetorquers**) slow the tumble after release and damp the swinging afterwards.

The question this repository answers is: **will the boom work?** That breaks into four parts:

1. Does it fit in the spacecraft when folded? (2U, 227 mm)
2. Does the spring open it reliably, and does it survive hitting the latch at the end?
3. After release, can the spacecraft stop tumbling, open the boom and end up pointing within 10 degrees of
   straight up?
4. How much power do the solar cells on the links give?

## The two tools

| Tool | What it answers | How to open it |
|---|---|---|
| **Deployment Lab** (`deploy_lab/Deployment Lab.html`) | Questions 1, 2 and 4: opening, friction, latch impact, pin and link strength, fit when folded, solar cells | Double-click the file. It runs in any browser, offline, with nothing to install. |
| **ggsim** (Python, `src/ggsim/`) | Question 3 and question 4 over whole orbits: tumbling, detumbling, capture, pointing, reliability | Needs Python. See [docs/GUIDE.md](docs/GUIDE.md), "Running ggsim". |

There is also the **Boom Tumble Replay** (`studies/Boom Tumble Replay.html`), a 3D replay of ggsim runs
from release to capture. Open it in a browser.

The two tools do different jobs. The Lab models the deployment in detail but assumes the spacecraft is
not spinning. ggsim models the spacecraft over many orbits but treats the deployment as a fixed motion. Use
the Lab for anything about the mechanism and ggsim for anything about pointing.

## Where things stand (1 Dec 2026, 10-stage design)

| Question | Answer | Why |
|---|---|---|
| Fits in 2U when folded? | **Yes** | 209 mm folded, against 227 mm available |
| Spring opens it? | **Yes, in 45 s** | The requirement is under 300 s |
| Enough spring margin by the standards? | **No** | ECSS margin -79%, NASA -46%: friction at the start could stop a weak spring |
| Survives the latch impact? | **No** | Arrives at 4.85 cm/s; the PTFE pins only survive 0.66 cm/s. Pin bending is the weak point |
| Stops tumbling? | **Yes** | About 1 hour from 10 deg/s (44 to 99 min across 16 random releases) with 0.2 A·m² magnetorquers |
| Points within 10 degrees? | **Barely, and it depends on the spacecraft's magnetism** | 97% of the time in the standard run (95% required). Reliability study pending |
| Solar power from the boom? | **About 0.14 to 0.47 W** averaged over an orbit | 66 cm² of cells; 0.65 W in full Sun on one side |

The two "No" answers are mechanism problems with known fixes (a softer latch, stiffer pins, a better
spring choice). Details and the full list are in [docs/GUIDE.md](docs/GUIDE.md), "Current status".

## Your first 15 minutes

1. Open `deploy_lab/Deployment Lab.html`. Read the banner at the top: it says whether the current design
   works and why not. Press play and watch the boom open.
2. Scroll to the charts. Each one asks a question ("Does it reach the latch gently?") and answers it with
   numbers.
3. Open `studies/Boom Tumble Replay.html`. Read the six answer cards, then press "Jump to: Boom opens" and
   play.
4. Skim [docs/GUIDE.md](docs/GUIDE.md), "Inputs that are still guesses". Most of the open questions are
   measurements nobody has made yet.

## Map of the documentation

| Document | Read it when |
|---|---|
| [docs/GUIDE.md](docs/GUIDE.md) | You want to use the tools, understand the results, or change the design |
| [docs/DEVELOPER.md](docs/DEVELOPER.md) | You want to change the code |
| [docs/GLOSSARY.md](docs/GLOSSARY.md) | A word or symbol is unfamiliar |
| [docs/HISTORY.md](docs/HISTORY.md) | You want to know why something is the way it is |
| [docs/MODEL.md](docs/MODEL.md) | You want the equations behind ggsim |
| [deploy_lab/README.md](deploy_lab/README.md) | You want the equations behind the Lab |
| [testing/README.md](testing/README.md) | You are about to measure something on the hardware |
| [verification/README.md](verification/README.md) | You want to check the simulations are right |
| [docs/findings/](docs/findings/) | You want the full reports behind the numbers above |

## Three rules that will save you time

1. **Commit before you run anything long.** Results files record which commit produced them.
2. **Change inputs, not code**, to try a new design. Almost everything is an input in the Lab's Design
   tab or in `config/prototype_assembly1.yaml`.
3. **Run the verification suite after any code change**: `python verification/run_all.py` (about 10
   minutes, 46 tests).
