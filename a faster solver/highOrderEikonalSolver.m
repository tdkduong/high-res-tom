% 3th order
function T= highOrderEikonalSolver(c, fixed_pt_list, dx, dy, X, Z)

interFS = 1000;
tolFS = 1e-6;
radius = 10;
P = 3;
[I, J] = size(c);
h = dx;

%% initialization of T
fixed_pt_coor = zeros(size(fixed_pt_list, 1), 2);
    fixed_pt_coor(1, :) = [(fixed_pt_list(1, 2)-1)*dx-1, (fixed_pt_list(1, 3)-1)*dy-1];
%     fixed_pt_coor(1, :) = [(fixed_pt_list(1, 2)-1)*dx, (fixed_pt_list(1, 3)-1)*dy];
T = TravelTime_solver(c, fixed_pt_list, dx, dy, I, J); 

%% initialization of tau_t
S = (1./c).^2;
S0 = S(fixed_pt_list(1, 2), fixed_pt_list(1, 3));
[Sx, Sy]  =gradient(S, dx, dy);
S1 = Sx(fixed_pt_list(1, 2), fixed_pt_list(1, 3)).*(X - fixed_pt_coor(1, 1)) + Sy(fixed_pt_list(1, 2), fixed_pt_list(1, 3)).*(Z - fixed_pt_coor(1, 2));
[Sxx, Sxy] = gradient(Sx, dx, dy);
[Syx, Syy] = gradient(Sy, dx, dy);
S2 = 0.5*( (X- fixed_pt_coor(1, 1)).^2.*Sxx(fixed_pt_list(1, 2), fixed_pt_list(1, 3)) + (Z-fixed_pt_coor(1, 2)).^2.*Syy(fixed_pt_list(1, 2), fixed_pt_list(1, 3)) + ...
    (X- fixed_pt_coor(1, 1)).*(Z-fixed_pt_coor(1, 2)).*Syx(fixed_pt_list(1, 2), fixed_pt_list(1, 3)) + (X-fixed_pt_coor(1, 1)).*(Z-fixed_pt_coor(1, 2)).*Sxy(fixed_pt_list(1, 2), fixed_pt_list(1, 3)));

T2 = S0 * ((X-fixed_pt_coor(1, 1)).^2 + (Z-fixed_pt_coor(1, 2)).^2);
T3 = 0.5*S1.*((X-fixed_pt_coor(1, 1)).^2 + (Z-fixed_pt_coor(1, 2)).^2);
[S1x, S1y] = gradient(S1, dx, dy);
T4 = ( 16*S0.*S2 - ( (X-fixed_pt_coor(1, 1)).^2 + (Z-fixed_pt_coor(1, 2)).^2) .* (S1x.^2+S1y.^2)) .* ((X-fixed_pt_coor(1, 1)).^2 + (Z-fixed_pt_coor(1, 2)).^2) / (48*S0);
tau_t =sqrt(T2 + T3 + T4);
[dx_tau_t, dy_tau_t] = gradient(tau_t, dx, dy);

%% initialization of tau_b
tau_b = T./tau_t;
tau_b(fixed_pt_list(1, 2), fixed_pt_list(1, 3)) = 1;

%% fast sweeping
interOrder = { [1, 1, I, 1, 1, J],...
    [1, 1, I, J, -1, 1],...
    [I, -1, 1, 1, 1, J],...
    [I, -1, 1, J, -1, 1]
};
inter_erro = zeros(interFS, 1);
for k = 1: interFS
    
    [Tx, Ty] = gradient(T, dx, dy);
    alphax = 2*max(max(2*abs(Tx)));
    alphay = 2*max(max(2*abs(Ty)));
        
    T_temp = T;
    order = interOrder{cast(mod(k-1, 4), "uint8") + 1};
    
    T = [0, T(1, :), 0; T(:, 1), T, T(:, end); 0, T(end, :), 0];
    T = [0, T(1, :), 0; T(:, 1), T, T(:, end); 0, T(end, :), 0];
    tau_b = [0, tau_b(1, :), 0; tau_b(:, 1), tau_b, tau_b(:, end); 0, tau_b(end, :), 0];
    tau_b = [0, tau_b(1, :), 0; tau_b(:, 1), tau_b, tau_b(:, end); 0, tau_b(end, :), 0];
    for i = order(1): order(2): order(3)
        for j = order(4): order(5): order(6)    
            
            it = i+2;
            jt = j+2;
            %% outside            
            if abs(i - fixed_pt_list(1, 2))>=radius || abs(j - fixed_pt_list(1, 3))>= radius
                [Tx_minus, Tx_plus] = WENO(T(it-2, jt), T(it-1, jt), T(it, jt), T(it+1, jt), T(it+2, jt), h);
                [Ty_minus, Ty_plus] = WENO(T(it, jt-2), T(it, jt-1), T(it, jt), T(it, jt+1), T(it, jt+2), h); 
                Tx_min = min(T(it, jt) - h*Tx_minus, T(it, jt) + h*Tx_plus);
                Ty_min = min(T(it, jt) - h*Ty_minus, T(it, jt) + h*Ty_plus);
                if abs(Tx_min - Ty_min) >= h/c(i, j)
                    T(it, jt) = min(Tx_min, Ty_min) + h/c(i, j);
                else
                    T(it, jt) = (Tx_min + Ty_min + sqrt(2*h^2/(c(i, j)^2) - (Tx_min-Ty_min)^2))/2;
                end
                
                if abs(i - fixed_pt_list(1, 2))<radius+2 && abs(j - fixed_pt_list(1, 3))< radius+2 && (abs(i - fixed_pt_list(1, 2))>2*(P-1) || abs(j - fixed_pt_list(1, 3))>2*(P-1))
                    tau_b(it, jt) = T(it, jt)./tau_t(i, j);
                end
            end
                
            %% inside
            if abs(i - fixed_pt_list(1, 2))<radius && abs(j - fixed_pt_list(1, 3))< radius && (abs(i - fixed_pt_list(1, 2))>2*(P-1) || abs(j - fixed_pt_list(1, 3))>2*(P-1))
                [tau_bx_minus, tau_bx_plus] = WENO(tau_b(it-2, jt), tau_b(it-1, jt), tau_b(it, jt), tau_b(it+1, jt), tau_b(it+2, jt), h);
                [tau_by_minus, tau_by_plus] = WENO(tau_b(it, jt-2), tau_b(it, jt-1), tau_b(it, jt), tau_b(it, jt+1), tau_b(it, jt+2), h); 

                tau_b(it, jt) = (h/(alphax + alphay)) * ( - ( tau_t(i, j)*(tau_bx_minus+tau_bx_plus)/2 + tau_b(it, jt)*dx_tau_t(i, j))^2 - ( tau_t(i, j)*(tau_by_minus+...
                        tau_by_plus)/2 + tau_b(it, jt)*dy_tau_t(i, j))^2 + 1/c(i, j)^2 + alphax*(tau_bx_plus-tau_bx_minus)/2 + alphay*(tau_by_plus-tau_by_minus)/2) + tau_b(it, jt);
                T(it, jt) = tau_t(i, j)*tau_b(it, jt);
            end
  
        end
    end
    
    T = T(3:end-2, 3:end-2);
    tau_b = tau_b(3:end-2, 3:end-2);
    inter_erro(k) = norm(T - T_temp)*dx*dx;
    if inter_erro(k) < tolFS
        break;
    end
end