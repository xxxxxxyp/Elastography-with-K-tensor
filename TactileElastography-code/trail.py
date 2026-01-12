import elastic_body_module
from example import read_mesh, save_as_eigen_format, read_vector_from_file
import numpy as np
import scipy.optimize as sp

def compute(times, model, iter):
    E = 0.2e6; nv = 0.49
    el = 0.001e6; eu = 100e6
    save_to_path = "results/"+ model + "/"

    nodes,cells=read_mesh("data/" + model +".msh")
    
    save_as_eigen_format(nodes, cells)

    elastic_body = elastic_body_module.ElasticBody(E, el, eu, times, nv)
    s = (E - el)/(eu - el) * np.ones(len(cells))

    if iter > 0:
        filename = save_to_path + 'we.txt'
        s = (read_vector_from_file(filename) - eu*np.ones(len(cells)))/(el - eu)
    
    list[]
    for i in range(len(cells)):
        list.append((0,1))

    result = sp.minimize(elastic_body.eqn, s, jac=elastic_body.jac, method='TNC', bounds=list,
                        options={'factr': 1e2,
                                 'maxfun': 500, 
                                 'xtol': 1e-100,
                                 'ftol': 1e-100,
                                 'gtol': 1e0,
                                 'disp': True})
    
    s = result.x
    we = s*el + eu*(np.ones(len(cells)) - s)
    loss = result.fun

    return we, loss

