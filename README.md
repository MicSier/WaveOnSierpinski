# Wave on Sierpinski

Simple python project simulating solution to wave equation on Sierpinski gasket according to my understanding of calculus on fractals.

---

## How to Run

1. Install dependencies:
    ```bash
    pip install numpy matplotlib scipy
    ```

2. Run the GUI:
    ```bash
    python main.py
    ```

3. Run the light-cone experiment for the d'Alembertian (uniform vs Kusuoka masses, levels 4–7, about 20 s):
    ```bash
    python lightcone.py
    ```
    It prints a table of front speeds and writes `lightcone.png`. See "The d'Alembertian" in MATH.md.

4. Run the energy-current experiment (energy and momentum conservation on the gasket vs a flat lattice, about 25 s):
    ```bash
    python current.py
    ```
    It prints a table and writes `current.png`.

5. Run the fractal-time experiment (time = Cantor set of dimension d < 1, space = real line, about 10 s):
    ```bash
    python cantor_time.py
    ```
    It prints tables and writes `cantor_time.png`. See "Fractal time" in MATH.md.

6. Run Voigt's test (periodic Cantor time: dispersion relation, momentum gaps, conserved Floquet energy, about 10 s):
    ```bash
    python voigt.py
    ```
    It prints tables and writes `voigt.png`.

7. Run the two-body experiment (two particles in 3D, periodic Cantor time, force carried by a wave field; about 4 minutes):
    ```bash
    python two_body.py
    ```
    It prints tables and writes `two_body.png`. See "Two particles interacting through waves in Cantor time" in MATH.md.

8. Run the breakup-time study (lifetime of a bound pair vs Cantor dimension d and particle size σ; about 15 minutes):
    ```bash
    python breakup.py
    ```
    It prints a table and writes `breakup.png`.

9. Confront the model with observations (GRB 221009A photons, GW170817, the Earth's orbit; about 2 seconds):
    ```bash
    python observations.py
    ```
    It prints the largest allowed 1 − d for each block length T and writes `observations.png`.
    
## GIF Examples

### 2D Animation

![Wave propagation 2D](2d.gif)

---

### 3D Animation

![Wave propagation 3D](3d.gif)

---

For explenation on math behind this project see MATH.md

