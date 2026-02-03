# A pond simulation with [FjordSim](https://github.com/NIVANorge/FjordSim.jl)

## Data preparation

In the preprocess folder there are Python Jupyter notebooks to make:
- A bathymetry file
- A forcing file 

## Installation

Python:
1. Install conda <https://conda-forge.org/download/>.
2. Create a conda environment `conda create --name pond python=3.12`
3. Activate the envoronment `conda activate pond`
4. Navigate to the pond directory
5. Install the dependencies `pip install -e .`

Julia:
1. Install julia <https://julialang.org/downloads/>.
2. Clone the repository.
3. Run Julia REPL from the directory with `Project.toml` and activate the environment: `julia --project`.
4. Enter the Pkg REPL by pressing `]` from Julia REPL.
5. Type `instantiate` to 'resolve' a `Manifest.toml` from a `Project.toml` to install and precompile dependency packages.

## Usage

Run simulation `julia --project simulation.jl`
