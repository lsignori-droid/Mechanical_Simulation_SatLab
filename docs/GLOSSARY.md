# Glossary

| Term | Meaning |
|---|---|
| **α (alpha)** | The link angle, measured from the boom axis. 77.73° when folded, 10° when open. The Lab's one moving coordinate |
| **A·m²** | Unit of magnetic dipole: how strong a magnet or magnetorquer is |
| **Albedo** | Sunlight reflected by the Earth. Adds a little solar power on the Earth-facing side |
| **B-dot** | A detumble law: the magnetorquers push against the change in the measured magnetic field, which slows any rotation. Named after dB/dt |
| **Beta angle (β)** | Angle between the Sun and the orbit plane. Decides how long the eclipse is and how the Sun falls on the boom |
| **Body / bus** | The 2U box of the spacecraft, without the boom |
| **Boom-axis damping** | Extra damping in the controller about the boom's own axis (`kd_boom_axis_mult`). Stops the boom spinning about itself after deployment |
| **Capture** | The boom reaching and staying near vertical after deployment |
| **Clopper-Pearson** | The method used to turn "n runs passed" into a reliability at a stated confidence |
| **Constant-force spring** | A coiled steel strip that pulls with nearly the same force over its whole length |
| **Coulomb friction** | Friction force that is a fixed fraction (μ) of the force pressing two surfaces together |
| **Detumble** | Slowing the spacecraft's rotation after release |
| **ECSS** | European Cooperation for Space Standardization. ECSS-E-ST-33-01C sets mechanism margins |
| **Gravity-gradient stabilization** | Using the slightly stronger gravity on the near end of a long spacecraft to keep it pointed at the Earth |
| **ggsim** | The Python attitude simulator in this repository |
| **IGRF** | International Geomagnetic Reference Field, the standard model of Earth's magnetic field |
| **Inertia (I)** | How hard a body is to turn. The open boom makes the transverse inertia much larger, which is what gives the stabilization |
| **Kickoff spring** | A small extra spring that helps only at the start of the stroke, where the main spring has least leverage |
| **Lab** | The Pantograph Deployment Lab, `deploy_lab/Deployment Lab.html` |
| **Latch** | The stop that holds the boom open. The impact against it is the hardest moment for the parts |
| **Layer gap** | The space between the two layers of links. The pin spans it, so a larger gap bends the pin more |
| **Libration** | The slow swinging of a gravity-gradient spacecraft about vertical. Pitch swings at about 1.73 times per orbit, roll at about 2 times |
| **LVLH** | Local vertical, local horizontal: the frame that turns with the orbit. Up is away from the Earth, forward is the direction of flight |
| **Magnetorquer** | A coil that makes a magnetic dipole when current flows. Pushing against the Earth's field gives a torque |
| **Margin** | How much stronger a part (or spring) is than it needs to be. 0% means just enough; negative means it fails |
| **Monte Carlo** | Running many cases with random inputs within their ranges to estimate how often the design works |
| **μ (mu)** | Friction coefficient |
| **NASA-STD-5017B** | NASA's mechanism design standard, also used for spring margins |
| **NRLMSIS** | Atmosphere density model used for drag torque (Python package `pymsis`) |
| **Pantograph** | The scissor linkage: pairs of crossed links joined by pins. Also called lazy tongs |
| **PD controller** | Proportional-derivative: a torque proportional to the angle error plus a torque proportional to the rate |
| **Pin A, pin B** | The two pins at the base of the boom. A is fixed; B slides toward A to open the boom |
| **Pointing fraction** | Share of time the boom is within 10° of vertical, from orbit 3 on. Required: 95% |
| **PLA** | Polylactic acid, the 3D-printing plastic the links are made of |
| **PTFE** | Polytetrafluoroethylene (Teflon). Low friction, but soft, so the pins bend easily |
| **Residual dipole** | The spacecraft's own leftover magnetism from electronics and batteries. The main threat to pointing |
| **Stage** | One scissor X: two crossed links. The current design has 10 stages, 20 links |
| **Stowed / folded** | The boom closed for launch |
| **Tilt** | Angle between the boom and straight up |
| **Tip-off rate** | The rotation the spacecraft has when it leaves the launcher. 10 °/s is used as a typical upper bound |
| **2U** | A CubeSat two units long, 10 × 10 × 22.7 cm |
| **Verification suite** | The 46 tests in `verification/` that compare the code with independent references |
