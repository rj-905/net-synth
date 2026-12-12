# synthtool

Deterministic one-port passive network synthesis from driving-point functions into compilable CircuiTikZ schematics and SPICE netlists.

---

## 1. Scope: Driving-Point Functions vs. Transfer Functions

`synthtool` synthesizes **passive one-port networks** from a driving-point function:
- **Driving-point impedance** $Z(s) = \frac{V(s)}{I(s)}$: the input impedance looking into a single terminal pair.
- **Driving-point admittance** $Y(s) = \frac{I(s)}{V(s)} = \frac{1}{Z(s)}$: the input admittance looking into a single terminal pair (specified via `--type Y`).

> [!IMPORTANT]
> **Driving-Point Function vs. Two-Port Voltage Transfer Function**:
> A voltage or current transfer function $H(s) = \frac{V_{\mathrm{out}}(s)}{V_{\mathrm{in}}(s)}$ describes transmission between two distinct ports (input and output) and requires two-port filter synthesis (e.g., Darlington synthesis with specified source and load terminations).
> `synthtool` synthesizes **one-port driving-point immittances** $Z(s)$ or $Y(s)$.

Supported network classes:
- **LC**: Lossless purely reactive networks (poles and zeros alternate on the $j\omega$-axis).
- **RC**: Dissipative resistive-capacitive networks (critical frequencies on the negative real axis, pole closest to origin).
- **RL**: Dissipative resistive-inductive networks (critical frequencies on the negative real axis, zero closest to origin).
- **RLC**: General positive-real functions synthesized via **Brune's theorem** using perfectly coupled inductors ($k = 1$).

---

## 2. Realization Architectures

| Form | Name | Network Topology | Method |
|---|---|---|---|
| `foster1` | Foster I | Series chain of parallel resonant/RC/RL blocks | Partial fraction expansion of $Z(s)$ |
| `foster2` | Foster II | Parallel branches of series resonant/RC/RL blocks | Partial fraction expansion of $Y(s)$ |
| `cauer1` | Cauer I | Ladder network (series and shunt arms) | Continued fraction expansion about $s = \infty$ |
| `cauer2` | Cauer II | Ladder network (series and shunt arms) | Continued fraction expansion about $s = 0$ |
| `brune` | Brune | Minimum-resistance removal + coupled coils ($k=1$) | Brune cycle (general RLC synthesis) |

---

## 3. Key Enhancements & Upgrades

1. **Exact Routh-Hurwitz Stability Engine**:
   Replaced tolerance-dependent root approximations with exact Routh-Hurwitz array computation over $\mathbb{Q}$, guaranteeing 100% deterministic positive-real testing.
2. **Brune Synthesis for General RLC Functions**:
   Extended capabilities beyond simple LC/RC/RL networks to arbitrary positive-real functions. Automatically detects minimum resistance $R_{\min} = \min_{\omega} \mathrm{Re}[Z(j\omega)]$, removes it, and synthesizes the Brune T-network with unity-coupled inductors ($L_1 L_2 + L_2 L_3 + L_3 L_1 = 0$).
3. **Robust Ladder Emitter**:
   Fixed layout and compilation issues for shunt-first and series-first continued fraction ladders. Every output compiles cleanly in `pdflatex` with `circuitikz` and `amsmath`.
4. **Frequency & Impedance Denormalization**:
   Supports `--zscale` and `--wscale` flags to convert from normalized $1\,\Omega, 1\,\mathrm{rad/s}$ designs to real-world engineering values with SI prefixes ($\mathrm{k}\Omega$, $\mathrm{mH}$, $\mu\mathrm{F}$, $\mathrm{pF}$).
5. **SPICE Netlist Emission**:
   Generates ready-to-simulate SPICE decks (`.cir`) with AC analysis sources via `--spice`.
6. **Symbolic Schematic Mode**:
   Generates component schematics labeled symbolically ($R_1, L_1, C_1$) via `--symbolic`.
7. **OCR Hardening**:
   Grayscale thresholding and contrast normalization for noisy images, coupled with an interactive confirmation and manual override loop.

---

## 4. Determinism Guarantee

Every step following input ingestion/OCR is strictly deterministic:
- No floating-point equality checks; exact SymPy rational arithmetic over $\mathbb{Q}$.
- Deterministic sorting of poles, residues, and branches.
- Fixed number formatting (`%.4g` in LaTeX, `%.6g` in console/SPICE).
- Golden fixture regression tests enforce byte-identical `.tex` output across environments.

---

## 5. Installation

```bash
cd synthtool
pip install -r requirements.txt
```

Prerequisites:
- Python 3.10+
- `sympy>=1.14.0`
- `Pillow>=8.0.0`
- Optional for OCR: `pytesseract` and system `tesseract-ocr` binary.
- Optional for compilation: TeX Live or MiKTeX with `circuitikz`.

---

## 6. CLI Usage & Examples

### Basic LC Synthesis
```bash
python -m synthtool --tf "(s^2+1)(s^2+9)/(s(s^2+4))" --form cauer1 --out lc_cauer1.tex
```

### RC Synthesis with Denormalization (1 kΩ, 1 MHz)
```bash
python -m synthtool --tf "(s+1)(s+3)/(s(s+2))" --form foster2 --zscale 1000 --wscale 6.283185e6 --out rc_denorm.tex --spice rc.cir
```

### General RLC Brune Synthesis
```bash
python -m synthtool --tf "(s^2+s+2)/(s^2+2*s+1)" --form brune --out brune.tex
```

### OCR from Image
```bash
python -m synthtool --image transfer_function.png --type Z
```

### Exit Codes
- `0`: Success.
- `2`: Invalid input / parse error / bad arguments.
- `3`: Not Positive-Real (prints all violated conditions).
- `4`: Valid Positive-Real but unsupported architecture (e.g. general RLC when `--no-brune` is specified).
- `5`: LaTeX compilation failed (`pdflatex`).

---

## 7. Running Tests

```bash
pytest tests -v
```
The test suite includes:
- Golden numerical verification against canonical circuit tables.
- Golden-file byte-identical `.tex` regression tests.
- Exact Routh-Hurwitz and positive-real property tests.
- Brune cycle theorem verification ($L_1 L_2 + L_2 L_3 + L_3 L_1 = 0$).
- Property tests on randomized interlaced LC, RC, and RL poles/zeros.
- Scaling, symbolic rendering, and SPICE netlist tests.
