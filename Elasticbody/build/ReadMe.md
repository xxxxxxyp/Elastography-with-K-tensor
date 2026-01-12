### Class `ElasticBody`

#### Constructor

```python

ElasticBody(E, lowerbound, upperbound, size)

```

- **Parameters**:

- `E` (float): inital setting of Young's modulus

- `lowerbound` (float): Lower bound of the computational domain

- `upperbound` (float): Upper bound of the computational domain

- `size` (int): sampling times

#### Methods

| Method          | Description                          | Example Call                |

|-----------------|--------------------------------------|-----------------------------|

| `load_data`     | Load sampling data| `body.load_data(cnt, filepath)`, where `cnt` is the starting count number of file: "pnt%i.txt"%cnt, "force%i.txt"%cnt, "A-%i.txt"%cnt, and "B-%i.txt"%cnt |

| `gen_grad_f`    | Generates internal force field       | `body.gen_grad_f()`        |

| `gen_K`         | Assemble stiffness matrix            | `body.gen_K()`             |

| `gen_due`       | Compute displacement increment       | `body.gen_due()`           |

| `eqn`           | Define equilibrium equations         | `body.eqn(s)`, where `s` is the scale vector in the bound       |

| `jac`           | Compute Jacobian matrix              | `body.jac(s)`       |

#### Public Attributes

| Attribute        | Type           | Description                      |

|------------------|----------------|----------------------------------|

| `f_sensor`       | `np.ndarray`   | Sensor force vector              |

| `we`             | `float`        | Young's Modulus vector of cells        |

| `due`            | `np.ndarray`   | partial derivative of the surface deformation with respect to the Young's modulus      |

| `due_sum`        | `np.ndarray`   | Accumulated B_list[i]@due  |

| `B_list`         | `List[np.array]` | List of selection matrices for touching points |

| `A_list`         | `List[np.array]` | List of constraint matrices for boundary condition|

| `nodes_rt_list`  | `List[np.array]` | List of real-time nodes       |