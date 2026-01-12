# Elastic Body Module

This is a C++ static library that provides functionality for simulating Neo-Hookean body mechanics. The library is wrapped using `pybind11` to enable seamless integration with Python.

## Features

- **Elastic Body Simulation**: The library provides a class `ElasticBody` that can be used to simulate the behavior of elastic bodies.
- **Data Loading**: Load data into the elastic body model.
- **Gradient Calculation**: Generate gradient functions for the elastic body.
- **Stiffness Matrix Generation**: Generate the stiffness matrix `K` for the elastic body.
- **Displacement Calculation**: Calculate the displacement `due` and its sum `due_sum`.
- **Equation and Jacobian**: Solve the equilibrium equation and compute the Jacobian matrix.

## Installation

### Prerequisites

- C++ compiler with C++11 support
- [pybind11](https://pybind11.readthedocs.io/en/stable/) for Python bindings
- Python 3.8

