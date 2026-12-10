# Hydrogen Excitation Efficiency Calculator by Gaussian laser beam

A tool for calculating hydrogen excitation efficiency for both single particles and particle bunches.

## Prerequisites

This package does not require **PyORBIT**. Before running the calculator, ensure your environment meets the following requirements:

- **Python 3**
- **C++ Compiler** (e.g., `g++`, `clang`, or MSVC — required by `cppyy` for runtime compilation)
- **Python Libraries:** `NumPy`, `SciPy`, and `cppyy`

## Installation

1. Clone or download this repository to your local machine.
2. Install the required Python dependencies:

```bash
pip install numpy scipy cppyy
```

## Usage Examples

Two example scripts are provided to demonstrate how to run the calculations:

### Single-Particle Calculation
To calculate the excitation efficiency for a single particle, run:

```bash
python main.py
```

### Bunch Calculation
To calculate the excitation efficiency for a particle bunch, run:

```bash
python BunchStripping.py
```
