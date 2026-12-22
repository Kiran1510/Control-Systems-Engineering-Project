# Control Systems Engineering Project
**Anti-Lock Braking System (ABS) Controller Design and Analysis**

This repository contains comprehensive analysis and implementation of observer-based state feedback control for automotive anti-lock braking systems using quarter-vehicle dynamics models.

## Author
**Kiran Sairam Bethi Balagangadaran**  
MS Robotics, Northeastern University  
Professor: Dr. Nivii Kalavakonda Chandrasekar  
Course: ME5659 - Control Systems Engineering

## Project Overview

This project demonstrates advanced control systems design techniques applied to automotive safety systems. Two comprehensive reports are included:

> The two PDF reports are included as submitted and contain the original claims (for example, slip regulation on the nonlinear plant and rejection of the friction drop). This README reflects what the scripts in `Matlab Code/` actually print and plot.

### 1. [Final Report - Observer-Based ABS Controller](Final%20Report%20Controls%20Systems.pdf)
**Complete system analysis and controller design for ABS**
- Nonlinear quarter-vehicle model with tire-road friction dynamics
- Linearization around λ* = 0.2, Vx* = 20 m/s (just past the dry-road friction peak at λ = 0.170)
- Stability, controllability, and observability analysis
- Standard form decomposition revealing unobservable position state
- State feedback controller design using pole placement
- Luenberger observer design for state estimation from slip measurements
- Simulation on the nonlinear plant, with and without a dry→wet friction change
- **Key Results:** On the linearized plant the observer-based controller regulates slip (171.08% overshoot, 2.911 s settling). On the nonlinear plant it does not: brake torque saturates at 0 Nm from t = 0.123 s and slip falls to 0 (steady-state error 0.200000). See [Performance Metrics](#performance-metrics).

### 2. [Extra Credit - Advanced Control Techniques](Extra%20Credit%20Control%20Systems.pdf)
**Minimum energy control and animated visualization**
- Minimum energy open-loop steering to equilibrium over T = 2 s (the simulated state ends at final deviation [-0.000103; -0.000197] from the target)
- Observer convergence demonstration with poor initial estimates
- Animated simulation of the observer-based controller on the linearized model (`sec53.m`)
- Animated GIF/AVI output with a heads-up display (HUD)
- **Key Results:** observer Vx error within 0.2 m/s from t = 0.475 s on the linearized model (`sec52.m`). In the animation (linearized model), slip swings from −1.576 (t = 0.21 s) to 1.452 (t = 1.19 s), outside the physical range 0-1 that the linear model does not enforce, and is 0.453 in the last frame (t = 2.40 s), so it has not yet reached 0.2.

## Technical Highlights

### System Model
- **Plant:** Nonlinear quarter-vehicle ABS model
- **States:** Stopping distance (Sx), vehicle velocity (Vx), slip ratio (λ)
- **Control Input:** Brake torque (0-1200 Nm)
- **Output:** Slip ratio λ, treated as directly measured (see Practical Implications)
- **Operating Point:** λ* = 0.2, Vx* = 20 m/s, slightly past the dry-road friction peak (peak at λ = 0.170; ∂μ/∂λ = −0.1464 at λ*)

### Control Architecture
```
Wheel Speed Sensors → Observer → State Feedback Controller → Brake Modulator → Vehicle Dynamics
                        ↑                                           ↓
                        └─────────── Slip Ratio Measurement ────────┘
```

### Key Achievements
- **Stability Analysis:** Identified unstable open-loop system with eigenvalues at {0, 0.0203, 2.9059} (`sec3_analysis.m`)
- **Controllability:** Full rank controllability matrix - all states controllable via brake torque
- **Observability:** Rank-2 observable subsystem [Vx, λ] sufficient for ABS control
- **Controller Design:** Pole placement with ts = 2s, ζ = 0.9 specifications
- **Observer Design:** Luenberger observer with poles 5× the controller poles (−10.000 ± 4.843j). On the linearized plant the Vx estimate is within 0.2 m/s (1% of Vx*) of the true value from t = 0.449 s (`sec42.m`); on the nonlinear plant it diverges (see Key Findings)
- **Performance:** 171.08% overshoot, 2.911 s settling on the linearized plant; slip is not regulated on the nonlinear plant (see [Performance Metrics](#performance-metrics))
- **Friction Change:** dry→wet switch at t = 0.5 s (`sec45.m`); it has no effect because slip has already collapsed to 0 (see Key Findings)
- **Minimum Energy Control:** open-loop input from the integrated controllability Gramian steers the linearized model from [21; 0.35] to final deviation [-0.000103; -0.000197] at T = 2 s, within actuator limits (496.74-844.20 Nm; peak |u − u*| = 228.654 Nm)
- **Animation:** GIF of the linearized closed loop showing car position, true vs. estimated Vx and λ, and a HUD

## Repository Structure
```
Control-Systems-Engineering-Project/
├── Matlab Code/           # MATLAB simulation files
│   ├── sec3_analysis.m   # Section 3: Linearization, eigenvalues, controllability/observability, standard form
│   ├── sec41.m           # Section 4.1: State feedback controller
│   ├── sec42.m           # Section 4.2: Luenberger observer
│   ├── sec43.m           # Section 4.3: Observer-based control (linear)
│   ├── sec44.m           # Section 4.4: Nonlinear plant application
│   ├── sec45.m           # Section 4.5: Dry→wet friction change
│   ├── sec51.m           # Section 5.1: Minimum energy control
│   ├── sec52.m           # Section 5.2: Observer convergence demo
│   ├── sec53.m           # Section 5.3: Animated ABS simulation
│   └── sec53.gif         # Animation output (6.63 MB)
├── Extra Credit Control Systems.pdf       # Extra credit report
├── Final Report Controls Systems.pdf      # Main project report
├── LICENSE                                # MIT License
└── README.md                              # This file
```

## Visualizations

### System Animation
The project includes an animated simulation (`sec53.gif`) showing:
- Vehicle position along roadway
- Real-time velocity tracking (true vs. estimated)
- Real-time slip ratio tracking (true vs. estimated)
- Heads-up display with system metrics
- Observer convergence from poor initial estimates

### Static Plots
All sections include comprehensive plots:
- State trajectories with equilibrium tracking
- Control effort within actuator limits
- Phase portraits showing system dynamics
- Estimation error decay (exponential convergence)
- Response to the dry→wet friction change (`sec45.m`)

## Getting Started

### Prerequisites
- MATLAB R2026a: all nine scripts run without errors. Older releases have not been tested.
- Control System Toolbox (`place`, `ss`, `lsim`)

### Running the Code

Each MATLAB file is self-contained and can be run independently:
```matlab
% Linearization and open-loop analysis
run('sec3_analysis.m')

% State feedback controller
run('sec41.m')

% Luenberger observer
run('sec42.m')

% Observer-based control on linear plant
run('sec43.m')

% Observer-based control on nonlinear plant
run('sec44.m')

% Nonlinear plant with dry→wet friction change
run('sec45.m')

% Minimum energy control
run('sec51.m')

% Observer convergence demonstration
run('sec52.m')

% Animated ABS simulation
run('sec53.m')
```

### Animation Instructions

To view the ABS animation:
1. Open `sec53.gif` in any image viewer
2. Or run `sec53.m` in MATLAB to generate a new animation
3. The original animation submitted with the extra-credit report, made before the integration fix, is on [Google Drive](https://drive.google.com/file/d/1JR51Bv2CDtsQCkMc6gjYQltOd6ImC8ex/view?usp=sharing)

## Technical Details

### Mathematical Formulation

**Nonlinear State Equations:**
```
ẋ₁ = x₂
ẋ₂ = -μ(x₃,x₂)Fₙ/m
ẋ₃ = -μ(x₃,x₂)Fₙ/x₂[(1-x₃)/m + R²/Jw] + R/(Jwx₂)u
```

**Friction Model (Burckhardt, with velocity term):**
```
μ(λ,Vx) = [c₁(1-e^(-c₂λ)) - c₃λ] · e^(-c₄Vx)
```
Dry road: c₁ = 1.2801, c₂ = 23.99, c₃ = 0.52, c₄ = 0.03. Wet road (`sec45.m`): c₁ = 0.70, c₂ = 15.00, c₃ = 0.35, c₄ = 0.03.

**Linearized System** (derived by central differences in `sec3_analysis.m`; the other scripts use these values typed to 4 decimals):
```
A = [0      1.0000   0     ]    B = [0      ]
    [0      0.1883   1.4362]        [0      ]
    [0      0.3178   2.7380]        [0.0146 ]

C = [0  0  1]
```

**Controller Design:**
- Desired poles: p = -2.000 ± 0.969j
- Feedback gains: K = [294.887, 474.404]

**Observer Design:**
- Observer poles: pobs = -10.000 ± 4.843j (5× faster)
- Observer gains: L = [401.871; 22.926]

### Performance Metrics

| Metric | Linear Plant (`sec43.m`) | Nonlinear Plant (`sec44.m`) |
|--------|-------------|-----------------|
| Overshoot (printed) | 171.08% | 50.09%, which is the initial slip λ₀ = 0.30 (max λ = 0.3002 at t = 0.001 s), not a response overshoot |
| Settling Time (±2% band) | 2.911s | Not settled within 5.0 s: slip first enters the band at 0.038 s on its way to 0 and does not return |
| Steady-State Error | 0.000129 | 0.200000 (slip ends at 0) |
| Control Effort | 656.40-764.75 Nm | 0-725.40 Nm; 0 Nm (brake released) from t = 0.123 s to the end |

`ts(2%)` is the time after which slip stays inside the ±2% band. The scripts also print the first entry into the band: 2.911 s for the linear plant (the same as the settling time) and 0.038 s for the nonlinear plant.

### Vehicle Parameters

| Parameter | Symbol | Value |
|-----------|--------|-------|
| Vehicle Mass | m | 342 kg |
| Wheel Inertia | Jw | 1.13 kg·m² |
| Wheel Radius | R | 0.33 m |
| Normal Force | Fₙ = m·g | 3355 N |
| Gravity | g | 9.81 m/s² |

## Key Findings

### 1. Stability Analysis
- Open-loop system is **unstable** with two positive eigenvalues
- The fast unstable mode (2.9059) comes mainly from the slip equation's diagonal term, A₃₃ = 2.7380. `sec3_analysis.m` splits it into 2.4242 from the negative friction slope (∂μ/∂λ = −0.1464) and 0.3138 (μ*g/Vx*) from the vehicle's deceleration. Linearized at the friction peak, where ∂μ/∂λ = 0, A₃₃ is still 0.3150, so operating past the peak makes the slip mode much more unstable but is not the only cause.
- Active feedback control is **necessary** for ABS operation

### 2. Controllability/Observability
- System is **fully controllable** via brake torque
- Position state is **unobservable** from slip measurements
- Observable subsystem [Vx, λ] is **sufficient** for ABS objectives

### 3. Controller Performance
- **Separation principle validated:** Observer-based control nearly identical to perfect state feedback
- **Nonlinear plant:** the linear design does not regulate slip. The observer's Vx estimate rises above 20 m/s, feedback on it cuts brake torque to 0 Nm by t = 0.123 s, and slip falls to 0. The cause is the linearization point: at λ* = 0.2 the vehicle decelerates at μ*·g = 6.2751 m/s² (`sec3_analysis.m`), so (Vx* = 20 m/s, λ* = 0.2) is not an equilibrium of the nonlinear model, and feedback that holds Vx at 20 m/s works against the deceleration that braking produces.
- **Friction change (dry→wet at t = 0.5 s):** the "45%" is the change in c₁ (1.2801 → 0.70, a 45.3% drop; c₂ and c₃ also change, see `sec45.m`). Friction at the operating point drops 48.9% (μ = 0.6397 → 0.3266). The change has no effect in `sec45.m`: slip has already collapsed to 0 and brake torque is saturated at 0 Nm by about 0.12 s, and at λ = 0 friction is 0 on either surface. Slip and torque after 0.5 s match `sec44.m` (no friction change) to within the solver tolerance, which is why both scripts print the same metrics.

### 4. Practical Implications
- **Measurement:** the only measured output is slip ratio λ, and the observer estimates Vx from it. In practice λ = 1 − Rω/Vx itself needs a vehicle-speed reference in addition to wheel speed; the model treats λ as directly measured.
- **Bounded control effort** within actuator limits (0-1200 Nm)
- **Observer convergence:** 0.449 s on the linearized plant (first time the Vx error is within 0.2 m/s, `sec42.m`). On the nonlinear plant the estimate diverges: 56.08 m/s at t = 5 s against a true 18.90 m/s (final values of the simulated trajectories `Vxhat_tr` and `Vx_tr` in `sec44.m`)
- **Model mismatch:** the design that works on the linearized plant does not carry over to the nonlinear plant (see Controller Performance above)

## Applications

This is a coursework study on a quarter-vehicle model, not a validated controller. Slip-ratio regulation of this kind is the problem addressed in automotive and motorcycle ABS, brake-by-wire systems, and aircraft anti-skid braking. A design for those would first need to regulate slip on the nonlinear plant (see Key Findings).

## Future Work

### Proposed Extensions
1. **LQR Optimization:** Replace pole placement with Linear Quadratic Regulator for optimal trade-off between performance and control effort
2. **Adaptive Observer:** Extended Kalman Filter to handle model mismatch on nonlinear plant
3. **Full Vehicle Model:** Extend to 4-wheel coordination with load transfer dynamics
4. **Road Surface Estimation:** Adaptive slip reference based on detected friction coefficient
5. **Multi-Objective Control:** Simultaneously optimize stopping distance and ride comfort

### Unmodeled Effects to Include
- Load transfer (front/rear weight distribution during braking)
- Road grade compensation (uphill/downhill operation)
- Tire temperature and wear dynamics
- Aerodynamic drag forces
- Suspension dynamics coupling

## References

### Control Theory
1. K. Ogata, *Modern Control Engineering*, 5th ed. Prentice Hall, 2010
2. H. K. Khalil, *Nonlinear Systems*, 3rd ed. Prentice Hall, 2002
3. B. Friedland, *Control System Design: An Introduction to State-Space Methods*, Dover, 2005

### Automotive Engineering
4. U. Kiencke, L. Nielsen, *Automotive Control Systems*, 2nd ed. Springer, 2004
5. R. Isermann, *Automotive Control*, 1st ed. Springer, 2021
6. H. Pacejka, *Tire and Vehicle Dynamics*, 3rd ed. Elsevier, 2012
7. R. Rajamani, *Vehicle Dynamics and Control*, 2nd ed. Springer, 2012

### ABS-Specific Literature
8. P. B. Bhivate, "Modelling & development of antilock braking system," B.Tech Thesis, NIT Rourkela, 2011
9. A. B. Sharkawy, "Genetic fuzzy self-tuning PID controllers for ABS," *Eng. App. of AI*, vol. 23, pp. 1041-1052, 2010
10. H. Mirzaeinejad, M. Mirzaei, "Non-linear control of wheel slip in ABS," *Control Eng. Practice*, vol. 18, pp. 918-926, 2010
11. S. Ç. Başlamişli et al., "Robust control of ABS," *Vehicle System Dynamics*, vol. 45, no. 3, pp. 217-232, 2007
12. S. B. Choi, "ABS with continuous wheel slip control," *IEEE Trans. Control Syst. Tech.*, vol. 16, no. 5, 2008

## Tools Used

- **MATLAB** - All simulations and plots (`Matlab Code/`)
- **LaTeX/Overleaf** - Professional technical report preparation
- **Claude AI** - Document formatting and structuring assistance
- **Microsoft Copilot** - MATLAB debugging and code optimization

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Acknowledgments

Special thanks to **Professor Dr. Nivii Kalavakonda Chandrasekar** for guidance throughout this project and for her expertise in control systems engineering at Northeastern University.

## Contact

**Kiran Sairam Bethi Balagangadaran**  
MS Robotics, Northeastern University  
Email: bethi.k@northeastern.edu  
GitHub: [@Kiran1510](https://github.com/Kiran1510)

---

*This project demonstrates advanced control system design techniques including linearization, stability analysis, controllability/observability decomposition, state feedback control, Luenberger observer design, and testing on the nonlinear dynamics - all applied to a practical automotive safety system.*
