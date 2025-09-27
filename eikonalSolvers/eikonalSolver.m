classdef eikonalSolver < handle
    properties
        c % Velocity field 
        dx % Spatial step size
        nx,ny; % size of mesh
        maxIter, tol % solver parameters
    end
    
    methods % public methods
        function obj = eikonalSolver(params)
            % Constructor
            % params: a struct that the user can setup and unpack all solvation
            % parameters from in a general way

            obj.dx = params.dx;
            [obj.nx, obj.ny] = deal(params.size(1), params.size(2));
            obj.maxIter = params.maxIter;
            obj.tol = params.tol;

        end

        function [T, converged] = solve(obj, c, src_loc)
            % 2D Gauss-Seidel Solver for eikonal equation: Maps c and the
            % source point location to a traveltime solution.
            % param c: velocity field (2D) 
            % param src_loc: Provides the location of the source point and
            % value (always zero in this case) in form {0, i, j}

            % Keep track of fixed points in the T field solution via
            % hashing.
            fixedPtMap = containers.Map('KeyType', 'int32', 'ValueType', 'logical');
            key = int32(src_loc(3) * 1e6 + src_loc(2)); % Assuming indices are integers, adjust the multiplier based on your index range
            fixedPtMap(key) = true;

            % Initial guess for T
            T = ones(size(c))*999;
            T(src_loc(3), src_loc(2)) = src_loc(1);

            % Controls sweeping direction, groups of 3 specify sweeping
            % direction
            iterOrder = {
                [1, 1, obj.nx, 1, 1, obj.ny],...
                [1, 1, obj.nx, obj.ny, -1, 1],...
                [obj.nx, -1, 1, 1, 1, obj.ny],...
                [obj.nx, -1, 1, obj.ny, -1, 1]
            };
            
            
            converged = false;
            for k = 1:obj.maxIter
                TPrev = T;
                
                % Choose sweeping scheme based on iteration #
                m = cast(mod(k-1, 4),"uint8")+1;
                scheme = iterOrder{m};
                xRange = scheme(1:3);
                zRange = scheme(4:6);

                % Iterate over i (x)
                for i = xRange(1):xRange(2):xRange(3)
                    % Iterate over j (z)
                    for j = zRange(1):zRange(2):zRange(3)
                        
                        % Compute the updated value of u at location (i, j)
                        if ~obj.isIndicesPresent(fixedPtMap, i,j)
                            T(i,j) = obj.computeUpdate(c, T, i, j);
                        end
                    end
                end

                % Check for convergence based on tolerance
                if norm(TPrev - T)*obj.dx^2 < obj.tol
                    converged = true;
                    break;
                end
            end
            
        end

    end 

    methods (Access=protected) % Internal computational tools
        
        function isPresent = isIndicesPresent(~, fixedPtMap, i, j) 
            % Check if indices tuple is present in the set
            key = int32(i * 1e6 + j);
            isPresent = isKey(fixedPtMap, key);
        end

        function Tij = computeUpdate(obj, c, T, i, j)
            % This function computes the next iteration's u value at a given location.
            % param u: current iterates solution with shape (xrange, zrange) 
            % param i,j: indices of current location being updated.

            a = obj.computeXMin(T, i, j);
            b = obj.computeYMin(T, i, j);
            if abs(a - b) >= obj.dx / c(i,j)
                uNew = min(a, b) + obj.dx / c(i,j);
            else
                uNew = 0.5*(a + b + sqrt(2 * (obj.dx/ c(i,j))^2 - (a - b)^2));
            end

            Tij = min(uNew, T(i,j));
        end

        function result = computeXMin(~, A, i, j)
            % Helper function to compute the xmin value at A(i,j) used in Gauss-Seidel
            [row, ~] = size(A);
            
            % Ensure indices are within bounds
            if i > 1 && i < row
                minVal = min(A(i-1, j), A(i+1, j));
            elseif i == 1
                minVal = A(i+1, j);
            elseif i == row
                minVal = A(i-1, j);
            else
                error('Invalid index i.');
            end
            
            result = minVal;
        end

        function result = computeYMin(~, A, i, j)
            % Helper function to compute the zmin value at A(i,j) used in Gauss-Seidel
            [~, col] = size(A);
            
            % Ensure indices are within bounds
            if j > 1 && j < col
                minVal = min(A(i, j-1), A(i, j+1));
            elseif j == 1
                minVal = A(i, j+1);
            elseif j == col
                minVal = A(i, j-1);
            else
                error('Invalid index j.');
            end
            
            result = minVal;
        end
    end
end
