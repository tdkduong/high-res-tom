classdef highOrderEikonalSolver < eikonalSolver
    properties
        radius 
        n % counts steps away from a source to apply local expansion
    end
    
    methods % public methods
        function obj = highOrderEikonalSolver(params)
            % Constructor

            obj@eikonalSolver(params);
            obj.radius = params.radius;
            obj.n = floor(obj.radius/(sqrt(2)*obj.dx));

        end

        function localExpand(obj, T, src_loc, x, z)
            % Uses local expansion technique near sources to avoid
            % singularities

            delx =double(x-src_loc(2))*obj.h;
            delz = double(z-src_loc(3))*obj.h;
            r_square = (delx^2 + delz^2);
            S0 = 1.0 / (obj.c(src_loc(2),src_loc(3))^2) ;
            S1 = obj.firstFiniteDifference(x,z, delx, delz);
            if ~obj.isIndicesPresent(T,x,z)
                obj.u(x,z) = sqrt(S0*r_square + 0.5*S1*r_square);
                obj.addFixedPt(obj.u(x,z),x,z)
            end
        end 

        function S1 = firstFiniteDifference(obj, c, i,j, delx, delz)
            % Computes finite difference 1st derivatives anywhere on mesh.
            % Uses central difference unless on a boundary then either
            % forward or backward differences
            dudx = 0;
            dudz = 0;
            if i+1 > obj.nx
                dudx = dudx + ((1.0 / (c(i,j)^2)) - (1.0 / (c(i-1,j)^2))) / obj.dx;
            elseif i-1 < 1
                dudx = dudx + ((1.0 / (c(i+1,j)^2)) - (1.0 / (c(i,j)^2))) / obj.dx;
            else
                dudx = dudx + ((1.0 / (c(i+1,j)^2)) - (1.0 / (c(i-1,j)^2))) / (2*obj.dx);
            end

            if j+1 > obj.nz
                dudz = dudz + ((1.0 / (c(i,j)^2)) - (1.0 / (c(i,j-1)^2))) / obj.dx;
            elseif j-1 < 1
                dudz = dudz + ((1.0 / (c(i,j+1)^2)) - (1.0 / (c(i,j)^2))) / obj.dx;
            else 
                dudz = dudz + ((1.0 / (c(i,j+1)^2)) - (1.0 / (c(i,j-1)^2))) / (2*obj.dx);
            end

            S1 = dudx*delx + dudz*delz;

        end

        function Tij = wenoUpdate(obj, fixedPtMap, c, T, i,j)
            rxneg = (1e-6 + (T(i,j)-2.0*T(i-1,j)+T(i-2,j))^2) ./ (1e-6 + (T(i+1,j)-2.0*T(i,j)+T(i-1,j))^2);
            rzneg = (1e-6 + (T(i,j)-2.0*T(i,j-1)+T(i,j-2))^2) ./ (1e-6 + (T(i,j+1)-2.0*T(i,j)+T(i,j-1))^2);
            rxpos = (1e-6 + (T(i+2,j)-2.0*T(i+1,j)+T(i,j))^2) ./ (1e-6 + (T(i+1,j)-2.0*T(i,j)+T(i-1,j))^2);
            rzpos = (1e-6 + (T(i,j+2)-2.0*T(i,j+1)+T(i,j))^2) ./ (1e-6 + (T(i,j+1)-2.0*T(i,j)+T(i,j-1))^2);

            wxneg = 1.0 ./ (1.0 + 2.0*rxneg^2);
            wzneg = 1.0 ./ (1.0 + 2.0*rzneg^2);
            wxpos = 1.0 ./ (1.0 + 2.0*rxpos^2);
            wzpos = 1.0 ./ (1.0 + 2.0*rzpos^2);
            
            Txneg = (1.0-wxneg)*(T(i+1,j) - T(i-1,j))./(2.0*obj.dx) + wxneg*(T(i-2,j)-4.0*T(i-1,j)+3.0*T(i,j))./(2.0*obj.dx);
            Tzneg = (1.0-wzneg)*(T(i,j+1) - T(i,j-1))./(2.0*obj.dx) + wzneg*(T(i,j-2)-4.0*T(i,j-1)+3.0*T(i,j))./(2.0*obj.dx);
            Txpos = (1.0-wxpos)*(T(i+1,j) - T(i-1,j))./(2.0*obj.dx) + wxpos*(-1.0*T(i+2,j)+4.0*T(i+1,j)-3.0*T(i,j))./(2.0*obj.dx);
            Tzpos = (1.0-wzpos)*(T(i,j+1) - T(i,j-1))./(2.0*obj.dx) + wzpos*(-1.0*T(i,j+2)+4.0*T(i,j+1)-3.0*T(i,j))./(2.0*obj.dx);
            
            Txmin = min(double(T(i,j)-obj.dx*Txneg), double(T(i,j)+obj.dx*Txpos));
            Tzmin = min(double(T(i,j)-obj.dx*Tzneg), double(T(i,j)+obj.dx*Tzpos));
            
            m = obj.dx/c(i,j);
            if ~obj.isIndicesPresent(fixedPtMap, i,j)
                            
                if abs(Txmin - Tzmin) >= m
                    Tij = min(Txmin, Tzmin) + m;
                else
                    Tij = 0.5*(Txmin + Tzmin) + 0.5*sqrt(2.0*m^2 - (Txmin-Tzmin)^2);
                end
            end
        end


       
        function [T, converged] = solve(obj, c, src_loc)
            % Gauss-Seidel Solver for a 2D problem

            % Hash map for all fixed points
            fixedPtMap = containers.Map('KeyType', 'int32', 'ValueType', 'logical');
            key = int32(src_loc(2) * 1e6 + src_loc(3)); % Assuming indices are integers, adjust the multiplier based on your index range
            fixedPtMap(key) = true;

            % Controls sweeping direction, groups of 3 specify sweeping
            % direction
            iterOrder = {
                [1, 1, obj.nx, 1, 1, obj.nz],...
                [1, 1, obj.nx, obj.nz, -1, 1],...
                [obj.nx, -1, 1, 1, 1, obj.nz],...
                [obj.nx, -1, 1, obj.nz, -1, 1]
            };

            % For initial guess, use parent solver's approximate solution
            [T,~] = solve@eikonalSolver(obj, c, src_loc);


%=========================== LOCAL BABICH EXPANSION =======================
          
            % limits of neighborhood "box"
            xlim = [max(1, src_loc(2)-obj.n), min(obj.nx, src_loc(2)+obj.n)];
            zlim = [max(1, src_loc(3)-obj.n), min(obj.nz, src_loc(3)+obj.n)];
            
            % Assign local neighborhood using expansion
            for x = xlim(1):xlim(2)
                for z = zlim(1):zlim(2)
                    delx =double(x-src_loc(2))*obj.dx;
                    delz = double(z-src_loc(3))*obj.dx;
                    r_square = (delx^2 + delz^2);
                    S0 = 1.0 / (c(src_loc(2), src_loc(3))^2) ;
                    S1 = obj.firstFiniteDifference(c, x,z, delx, delz);
                    if ~obj.isIndicesPresent(fixedPtMap,x,z)
                        T(x,z) = sqrt(S0*r_square + 0.5*S1*r_square);
                        key = int32(x * 1e6 + z);
                        fixedPtMap(key) = true;
                    end

                end
            end
%==========================================================================
  
            converged = false;
            for k = 1:obj.maxIter
                TPrev = T;
                
                % Choose sweeping scheme based on iteration #
                m = cast(mod(k, 4)+1,"uint8");
                scheme = iterOrder{m};
                xRange = scheme(1:3);
                zRange = scheme(4:6);
                
                % Iterate over i (x)
                for i = xRange(1):xRange(2):xRange(3)
                    % Iterate over j (z)
                    for j = zRange(1):zRange(2):zRange(3)                    
                        % Compute the updated value of u at location (i, j)
                        if ~obj.isIndicesPresent(fixedPtMap, i,j)
                            
                            % Edge cases; just compute 1st order update
                            if i < 3 || j < 3 || i > obj.nx-2 || j > obj.nz-2
                                T(i,j) = obj.computeUpdate(c, T, i, j);
                            else
                                T(i,j) = obj.wenoUpdate(fixedPtMap, c, T, i,j);
                            end 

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
    
end