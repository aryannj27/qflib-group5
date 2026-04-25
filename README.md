# QFGB8960 Final Project - Group 5

## Project: Delta Hedging Simulation

### Team Setup Instructions

1. **Clone the repository**
   ```
   git clone <repo-url>
   ```

2. **Set up Python environment (Windows)**
   - Install Miniconda
   - Create environment: `conda create -n qfgb python=3.12 numpy matplotlib jupyter`
   - Activate: `conda activate qfgb`

3. **Update CMakeLists.txt path**
   - Open `pyqflib/CMakeLists.txt`
   - Change line 3 to your miniconda path:
     ```
     set(PYTHON_HOME "C:/Users/YOUR_USERNAME/miniconda3/envs/qfgb")
     ```

4. **Build with Visual Studio 2026**
   - File → Open → Folder → select `qflib-1.0.0`
   - Wait for CMake to configure
   - Build → Build All

5. **Run Jupyter notebook**
   ```
   cd examples/Python
   python -m jupyter notebook
   ```
   - Open `Group5-FinalProject.ipynb`

### Project Files

- `qflib/math/stats/histogramcalculator.hpp` - Histogram calculator class
- `qflib/pricers/bsmcsimpledeltahedger.hpp` - Delta hedging simulator
- `pyqflib/pyfunctions5.hpp` - Python interface for BSHedge
- `examples/Python/Group5-FinalProject.ipynb` - Results notebook

### Deliverables

- [ ] Group5-TechnicalDocument.pdf
- [ ] Group5-Presentation.pdf
- [ ] Group5-qflib.zip (this code)
- [ ] Group5-FinalProject.ipynb (in examples/Python/)
