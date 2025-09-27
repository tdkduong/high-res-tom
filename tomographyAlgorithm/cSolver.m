classdef cSolver < handle
    % This class handles the abstraction of using all solvers. Solvers can
    % be interchanged at so long as the required methods exist to
    % facilitate new contributions. 

    properties
        tSolver
        lambdaSolver
        c0SolverFuncHandle % The function that computes an initial guess. 
        ptSources
        tStars

        maxIter
        tol
        epsilon
    end

    methods
        function obj = cSolver(config)
            
            % Eikonal Eqn Solver Constructor; Determines which solver is
            % desired then constructs an instance with provided params list
    
            tSolverConstructor = str2func(config.tSolver.type);
            obj.tSolver = feval(tSolverConstructor, config.tSolver.params);
        
            % Adjoint State Eqn Solver Constructor; Like above, choose
            % desired solver, provide requisite parameters and construction 
            % is automated.

            lambdaSolverConstructor = str2func(config.lambdaSolver.type);
            obj.lambdaSolver = feval(lambdaSolverConstructor, config.lambdaSolver.params);
            obj.c0SolverFuncHandle = config.c0FuncHandle;

            % Other solvation parameters
            obj.ptSources = config.ptSources;
            obj.tStars = config.tStars;
            obj.maxIter = config.maxIter;
            obj.tol = config.tol;
            obj.epsilon = config.epsilon;
        end

        function [c, totalEnergy] = solve(obj, c)
            % Tomography solver. Maps an initial guess 'c' of the domain
            % interior velocity field to a final solution of c.
            % param c: the velocity field (2D mesh).

            % Initialize parallel pool outside the loop
            poolobj = gcp('nocreate'); % Get current parallel pool
            if isempty(poolobj)
                parpool(4); % Start parallel pool if not already running
            end
            
            totalEnergy = zeros(1, obj.maxIter);
            for k = 1:obj.maxIter
                betas = 0;
                E = 0;
               
                parfor i = 1:length(obj.ptSources)
                    src_loc = obj.ptSources(i, 1:3);
                    [T, ~] = obj.tSolver.solve(c, src_loc);

                    [lambdaf, ~] = obj.lambdaSolver.solve(T, squeeze(obj.tStars(i,:,:))); 
                    [lambda1, ~] = obj.lambdaSolver.solve(T, T+1); 
         
                    beta = lambdaf ./ lambda1;
                    betas = betas + beta;
                    
                    % Calculate energy for this solver pair and store it
                    E = E + energyFun(T, squeeze(obj.tStars(i, :, :)), obj.tSolver.dx, obj.tSolver.dx);
                   
                end
                totalEnergy(k) = E;


                % Calculate cstar using the total betas and update c
                cstar = betas ./ c.^3;

                % Update c using cStarSolver (assuming it applies to all solvers equally; may need adjustment)
                cstar = -1*obj.c0SolverFuncHandle(zeros(obj.tSolver.nx, obj.tSolver.nz), cstar, obj.tSolver.dx, obj.tSolver.dx, 1);
                c = c + obj.epsilon * cstar;
                
                % Display energy every 10 iterations
                if mod(k, 10) == 0
                    disp(['Iteration: ', num2str(k), ' Energy: ', num2str(totalEnergy(k))]);
                end
            
                % Check for convergence or energy increase (termination criteria)
                if k > 1
                    if totalEnergy(k) < obj.tol
                       break;
                    end
                end
            end
        end
    end
end
