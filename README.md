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
    
## GIF Examples

### 2D Animation

![Wave propagation 2D](2d.gif)

---

### 3D Animation

![Wave propagation 3D](3d.gif)

---

For explenation on math behind this project see MATH.md

