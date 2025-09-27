classdef lambdaSolver < handle
    % Low order adjoint state solver

    properties
        dx; % spatial step size
        I,J % matrix size
        maxIter, tol % solver parameters
    end

    methods
        function obj = lambdaSolver(params)
            % Constructor for adjoint state solver object        
            % params: a struct that the user can setup and unpack all solvation
            % parameters from in a general way

            obj.dx = params.dx;
            [obj.I,obj.J] = deal(params.size(1), params.size(2));
            obj.maxIter= params.maxIter; 
            obj.tol = params.tol;
        end

        function [lambda, error] = solve(obj, T, T_star)
            % Maps T, T_star to the lambda (adjoint state) field
            % T: 2D mesh of a traveltime
            % T_star: 2D mesh  used for boundary

            lambda = ones(obj.I, obj.J);
            for i = 1:obj.I
                lambda(i, 1) = (T_star(i, 1) - T(i, 1)) / (-(T(i, 2) - T(i, 1)) / obj.dx);  % left
                lambda(i, obj.J) = (T_star(i, obj.J) - T(i, obj.J)) / ((T(i, obj.J) - T(i, obj.J - 1)) / obj.dx);   % right
            end
            for j = 1:obj.J
                lambda(1, j) = (T_star(1, j) - T(1, j)) / (-(T(2, j) - T(1, j)) / obj.dx); % up
                lambda(obj.I, j) = (T_star(obj.I, j) - T(obj.I, j)) / ((T(obj.I, j) - T(obj.I - 1, j)) / obj.dx); % down
            end


            %% preparation
            a_plus = zeros(obj.I, obj.J);
            a_minus = zeros(obj.I, obj.J);
            b_plus = zeros(obj.I, obj.J);
            b_minus = zeros(obj.I, obj.J);
            
            for i = 2:obj.I-1
                for j = 2:obj.J-1
                    a_plus(i, j) = -(T(i+1, j) - T(i, j)) / obj.dx;
                    b_plus(i, j) = -(T(i, j+1) - T(i, j)) / obj.dx;
                    a_minus(i, j) = -(T(i, j) - T(i-1, j)) / obj.dx;
                    b_minus(i, j) = -(T(i, j) - T(i, j-1)) / obj.dx;
                end
            end
            
            a_plus_p = (a_plus + abs(a_plus)) / 2;
            a_plus_m = (a_plus - abs(a_plus)) / 2;
            a_minus_p = (a_minus + abs(a_minus)) / 2;
            a_minus_m = (a_minus - abs(a_minus)) / 2;
            b_plus_p = (b_plus + abs(b_plus)) / 2;
            b_plus_m = (b_plus - abs(b_plus)) / 2;
            b_minus_p = (b_minus + abs(b_minus)) / 2;
            b_minus_m = (b_minus - abs(b_minus)) / 2;
            
            
            %% fast sweeping
            iterOrder = {
                [2, 1, obj.I-1, 2, 1, obj.J-1],...
                [2, 1, obj.I-1, obj.J-1, -1, 2],...
                [obj.I-1, -1, 2, 2, 1, obj.J-1],...
                [obj.I-1, -1, 2, obj.J-1, -1, 2]
            };
            
            error = zeros(obj.maxIter, 1);
            for k = 1: obj.maxIter
                
                lambda_temp = lambda;
                order = iterOrder{cast(mod(k-1, 4), "uint8") + 1};
                for i = order(1): order(2): order(3)
                    for j = order(4): order(5): order(6)
                        
                        temp1 = (a_plus_p(i, j) - a_minus_m(i, j)) / obj.dx + (b_plus_p(i, j) - b_minus_m(i, j)) / obj.dx + eps;
                        temp2 = (a_minus_p(i, j) * lambda(i-1, j) - a_plus_m(i, j) * lambda(i+1, j) ) / obj.dx;
                        temp3 = (b_minus_p(i, j) * lambda(i, j-1) - b_plus_m(i, j) * lambda(i, j+1) ) / obj.dx;
                        lambda(i, j) = temp1^(-1) * (temp2 + temp3);
                        
                    end
                end
                
                error(k) = norm(lambda - lambda_temp)*obj.dx^2;
                if error(k) < obj.tol
                    break;
                end
            end
        end
    end
end
