## Tomography Algorithm

The cSolver.m file contains the highly modular implementation that greatly facilitates the exchange of different eikonal and adjoint state solvers and their parameters (which 
can be any type/length). Hence, it is very simple to contribute new solvers without changing the entire solvation pipeline. 

## Using the Solver

### Setting up the Solver
When creating a new cSolver object, the user has great flexibility with what information they wish to provide. The signature for the constructor is:
```
obj = cSolver(config)
```

That's it! Here, config is a custom data structure (a [Matlab struct](https://www.mathworks.com/help/matlab/ref/struct.html)) with a few requisite properties and a great amount of flexibility otherwise.
An example of how to create one is contained in [cSolveExample](cSolveExample.mlx). There are a few things that must be included in the config struct: 

- ```config.tSolver.type```: The class name of the eikonal equation solver
- ```config.tSolver.params```: The required arguments to construct an eikonal solver object
- ```config.lambdaSolver.type```: The class name of the lambda equation solver
- ```config.lambdaSolver.params```: The required arguments to construct a lambda solver object
- ```config.c0FuncHandle```: The function to compute velocity field guesses with smoothing (this may eventually be removed and directly incorporated)
- ```config.ptSources```: A list of all point source locations for which a measurement was recorded (each element has form {0, i, j})
- ```config.tStars```: The corresponding measurements for the above ptSources (each element is a 2D array)
- ```config.maxIter```: Maximum number of iterations to try and update the guess of c
- ```config.tol```: Threshold for energy to fall below for successful termination
- ```config.epsilon```: Update step size, controls how big a step to take in the gradient direction

Because we leave ```config.tSolver.params``` and ```config.lambdaSolver.params``` as structs themselves, a new solver with a completely different number of parameters
can be easily swapped in just by changing the type of the solver and creating the appropriate params struct (again, see [cSolveExample](cSolveExample.mlx) for an example
on how to setup these structs for the eikonal and adjoint state solvers).

### Perform a Run

Once a solver object is setup, it is simple to run a calculation. We treat the ```solve()``` methods inherent to each solver in this project as mappings. So here, ```cSolver.solve(c0)``` maps an
initial guess of the field to a final solution of the field that is much improved. Thus, ```c0``` is the only parameter required, and is just a 2D array.
