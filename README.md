# high-res-tom

## Note
These code are the result of our team works, we used these for presentation, and I pushed here for demonstration.

## Problem Statement
This project provides solutions to the 2D computerized traveltime tomography reconstruction problem. The basic problem setup is as so: 

Suppose a 2D spatial domain exists in which it is desired to know the interior composition. Since the domain can only be observed from limited points (often just the boundary), one can try and determine internal features by probing the domain with waves at different source locations and measuring the traveltime to the boundary. 
It is known the waves obey the eikonal equation, and the theory of inverting for the interior velocity field using the adjoint state method
been extensively developed and addressed in:

[Jianliang Qian Publications](https://users.math.msu.edu/users/jqian/papers/index.html).

## Implementation
To facilitate the comparison and contributions of different solvers and promote maximal generality, we wrote an OOP implementation of our solvers. Each solver directory
expands on its specific requirements, but some general philosophy can be summarized as so:

- Solver class constructors should take all solvation-specific parameters in a single custom Matlab struct. This allows an arbitrary number/type of parameters to be taken in and requires no assumptions of the interior logic of the solver.
- Solve functions should serve as mappings between variables/fields, avoiding memory copying as much as possible.
- The only requirements for creating a new solver should be that the constructor and solve method signatures are consistent with our implementation and their output types/shapes. Any interior logic is up to the developer.

## Getting Started
The overall algorithm is written in the tomographyAlgorithm directory. A useful notebook example can be found there, and other problems are available in the examples folder. Specifically, it is useful to see how a configuration struct is set up, and how this generality extends through the entire code. 
Finally, for help desiging your own solvers, consult the following articles about: [Matlab copy-on-write](https://www.mathworks.com/help/matlab/matlab_prog/avoid-unnecessary-copies-of-data.html), 
[OOP Programming in Matlab](https://www.mathworks.com/company/technical-articles/introduction-to-object-oriented-programming-in-matlab.html), [Handle Classes vs. Value Classes](https://www.mathworks.com/help/matlab/matlab_oop/comparing-handle-and-value-classes.html).
