%% ============================================================
%  Multi-period SOCP-OPF + UC over n_n samples, solved with COPT
%  (Cardinal Optimizer) via YALMIP instead of Gurobi.
%
%  Requirements:
%    - COPT installed + valid licence
%    - COPT-MATLAB toolbox installed (coptmex_install)
%    - YALMIP release >= R20230622 (COPT interface)
%  Check with:  which coptmex   /   optimize([],[],sdpsettings('solver','copt'))
% ============================================================

% load('data_118bus.mat')
tic

n_w    = 2;    % number of wind farms
n_g    = 54;   % number of generators
n_d    = 91;   % number of loads
n_line = 186;  % number of transmission lines
n_t    = 24;   % number of operating hours
n_b    = 118;  % number of buses
n_n    = 5000; % number of samples

mpc = case118;
[Ybus, Yf, Yt] = makeYbus(mpc);
PTDF = makePTDF(mpc);
Hg = PTDF*busgen;
Hw = PTDF*buswind;
Hl = PTDF*busload;
W  = [300,300];

% ---- switches -------------------------------------------------
SPARSE_CS   = true;   % only build c/s cones for pairs joined by a line
USE_MIPSTART= true;   % try to pass the warm start to COPT
FIX_BINARIES= false;  % true -> fix x,u to the predicted values (pure SOCP)
% ---------------------------------------------------------------

% Unordered bus pairs that are actually connected. For every other pair
% c(i,j) and s(i,j) appear in NO other constraint or in the objective, so
% their cones are dead weight: 6903 pairs -> 186 pairs per hour.
pairs = unique(sort(line_bus(:,1:2),2),'rows');

% ---- COPT options ---------------------------------------------
% YALMIP forwards anything under the 'copt' field to the solver.
% Parameter names are COPT's own (RelGap, TimeLimit, Threads, Logging...).
ops = sdpsettings('solver','copt', ...
                  'verbose',0, ...
                  'usex0',USE_MIPSTART, ...
                  'savesolveroutput',1, ...
                  'savesolverinput',1);
ops.copt.RelGap    = 1e-4;
ops.copt.TimeLimit = 300;
% ops.copt.Threads = 8;
% ops.copt.Logging = 0;

time_real3 = zeros(1,n_n);
obj_val    = zeros(1,n_n);

%% Solving for each sample
for n = 1:n_n

    wp(1,1:n_t) = Windfarm1(1:n_t,1)'.*xx_new(n,1)*W(1);
    wp(2,1:n_t) = Windfarm2(1:n_t,1)'.*xx_new(n,2)*W(2);
    for i = 1:n_d
        pd(i,1:n_t) = Demand1(1:n_t,1)'.*xx_new(n,i+2)*Ld(i);
        qd(i,1:n_t) = Demand1(1:n_t,1)'.*xx_new(n,i+2)*Lq(i);   % was named pq
    end

    % ---- variables ----
    p   = sdpvar(n_g,n_t,'full');
    q   = sdpvar(n_g,n_t,'full');
    c   = sdpvar(n_b,n_b,n_t,'full');
    s   = sdpvar(n_b,n_b,n_t,'full');
    ws  = sdpvar(n_b,n_t,'full');
    ls  = sdpvar(n_b,n_t,'full');
    wsq = sdpvar(n_b,n_t,'full');
    lsq = sdpvar(n_b,n_t,'full');
    x   = binvar(n_g,n_t,'full');
    u   = binvar(n_g,n_t,'full');

    Constraints = [];
    Constraints = [Constraints, ls  >= zeros(n_b,n_t)];
    Constraints = [Constraints, ws  >= zeros(n_b,n_t)];
    Constraints = [Constraints, lsq >= zeros(n_b,n_t)];
    Constraints = [Constraints, wsq >= zeros(n_b,n_t)];

    % ---- voltage magnitude limits ----
    for t = 1:n_t
        for i = 1:n_b
            Constraints = [Constraints, c(i,i,t) <= Vmax(i)^2];
            Constraints = [Constraints, c(i,i,t) >= Vmin(i)^2];
        end
    end

    % ---- symmetry + rotated SOC (SDP rank relaxation) ----
    if SPARSE_CS
        for t = 1:n_t
            for k = 1:size(pairs,1)
                i = pairs(k,1); j = pairs(k,2);
                Constraints = [Constraints, c(i,j,t) ==  c(j,i,t)];
                Constraints = [Constraints, s(i,j,t) == -s(j,i,t)];
                Constraints = [Constraints, ...
                    norm([2*c(i,j,t); 2*s(i,j,t); c(i,i,t)-c(j,j,t)],2) ...
                    <= c(i,i,t)+c(j,j,t)];
            end
        end
    else
        for t = 1:n_t
            for i = 1:n_b
                for j = i+1:n_b
                    Constraints = [Constraints, c(i,j,t) ==  c(j,i,t)];
                    Constraints = [Constraints, s(i,j,t) == -s(j,i,t)];
                    Constraints = [Constraints, ...
                        norm([2*c(i,j,t); 2*s(i,j,t); c(i,i,t)-c(j,j,t)],2) ...
                        <= c(i,i,t)+c(j,j,t)];
                end
            end
        end
    end

    % ---- nodal power balance ----
    for t = 1:n_t
        for i = 1:n_b
            delta = [line_bus(line_bus(:,2)==i,1); line_bus(line_bus(:,1)==i,2)];
            if ~isempty(delta)
                Constraints = [Constraints, ...
                    busgen(i,:)*p(:,t) + buswind(i,:)*wp(:,t) - busload(i,:)*pd(:,t) ...
                    - ws(i,t) + ls(i,t) == ...
                    (-real(Ybus(i,delta))*ones(length(delta),1)*c(i,i,t) ...
                     + real(Ybus(i,delta))*c(i,delta,t)' ...
                     - imag(Ybus(i,delta))*s(i,delta,t)')*100];
                Constraints = [Constraints, ...
                    busgen(i,:)*q(:,t) - busload(i,:)*qd(:,t) ...
                    - wsq(i,t) + lsq(i,t) == ...
                    ( imag(Ybus(i,delta))*ones(length(delta),1)*c(i,i,t) ...
                     - imag(Ybus(i,delta))*c(i,delta,t)' ...
                     - real(Ybus(i,delta))*s(i,delta,t)')*100];
            else
                Constraints = [Constraints, ...
                    busgen(i,:)*p(:,t) + buswind(i,:)*wp(:,t) - busload(i,:)*pd(:,t) ...
                    - ws(i,t) + ls(i,t) == 0];
                Constraints = [Constraints, ...
                    busgen(i,:)*q(:,t) - busload(i,:)*qd(:,t) ...
                    - wsq(i,t) + lsq(i,t) == 0];
            end
        end
    end

    % ---- generating units ----
    for t = 1:n_t
        for j = 1:n_g
            Constraints = [Constraints, p(j,t) <= pgmax(j)*x(j,t)];
            Constraints = [Constraints, p(j,t) >= pgmin(j)*x(j,t)];
            Constraints = [Constraints, q(j,t) <= qgmax(j)*x(j,t)];
            Constraints = [Constraints, q(j,t) >= qgmin(j)*x(j,t)];
        end
    end

    for t = 2:n_t
        for j = 1:n_g
            Constraints = [Constraints, p(j,t)-p(j,t-1) <= ru(j)];
            Constraints = [Constraints, p(j,t-1)-p(j,t) <= rd(j)];
        end
    end

    for t = 2:n_t
        for j = 1:n_g
            Constraints = [Constraints, u(j,t) >= x(j,t)-x(j,t-1)];
        end
    end

    % ---- min up / down time ----
    for j = 1:n_g
        for t = lu(j)+1:n_t
            Constraints = [Constraints, sum(u(j,t-lu(j)+1:t)) <= x(j,t)];
        end
        for t = ld(j)+1:n_t
            Constraints = [Constraints, sum(u(j,t-ld(j)+1:t)) <= 1-x(j,t-ld(j))];
        end
    end

    % ---- transmission (apparent power) limits ----
    % Written as norm(...) <= fmax so YALMIP hands COPT a second-order cone
    % directly instead of a convex quadratic constraint.
    for t = 1:n_t
        for i = 1:n_line
            b_f = line_bus(i,1);
            b_t = line_bus(i,2);

            Pf = -real(Ybus(b_f,b_t))*c(b_f,b_f,t) + real(Ybus(b_f,b_t))*c(b_f,b_t,t) ...
                 - imag(Ybus(b_f,b_t))*s(b_f,b_t,t);
            Qf =  imag(Ybus(b_f,b_t))*c(b_f,b_f,t) - imag(Ybus(b_f,b_t))*c(b_f,b_t,t) ...
                 - real(Ybus(b_f,b_t))*s(b_f,b_t,t);
            Constraints = [Constraints, norm([Pf;Qf],2) <= fmax(i)];

            Pt = -real(Ybus(b_t,b_f))*c(b_t,b_t,t) + real(Ybus(b_t,b_f))*c(b_t,b_f,t) ...
                 - imag(Ybus(b_t,b_f))*s(b_t,b_f,t);
            Qt =  imag(Ybus(b_t,b_f))*c(b_t,b_t,t) - imag(Ybus(b_t,b_f))*c(b_t,b_f,t) ...
                 - real(Ybus(b_t,b_f))*s(b_t,b_f,t);
            Constraints = [Constraints, norm([Pt;Qt],2) <= fmax(i)];
        end
    end

    % ---- objective ----
    Objective = 0;
    for t = 1:n_t
        Objective = Objective ...
            + cost_op(1:n_g)'*p(1:n_g,t) + cost_st(1:n_g)'*u(1:n_g,t) ...
            + 10000*ones(1,n_b)*(ls(1:n_b,t)+lsq(1:n_b,t)) ...
            + 10000*ones(1,n_b)*(ws(1:n_b,t)+wsq(1:n_b,t));
    end

    % ---- warm start ----
    % NOTE: the original code did assign(x,Active1{n}.x) and then
    % assign(x,x1), which silently threw the first assignment away.
    x0 = Active1{n}.x;
    u0 = Active1{n}.u;

    if FIX_BINARIES
        % Deterministic fallback: trust the predicted commitment and solve
        % the remaining continuous SOCP. Always works, no MIP start needed.
        Constraints = [Constraints, x == x0, u == u0];
    else
        assign(x, x0);
        assign(u, u0);
    end

    sol = optimize(Constraints, Objective, ops);

    time_real3(n) = sol.solvertime;

    if sol.problem == 0 || sol.problem == 3   % solved / stopped at limit
        obj_val(n) = value(Objective);
        pval{n} = value(p);
        xval{n} = value(x);
        uval{n} = value(u);
    else
        obj_val(n) = NaN;
        warning('Sample %d: %s', n, yalmiperror(sol.problem));
    end

    % One-off check that the MIP start actually reached the solver:
    % if n==1, disp(fieldnames(sol.solverinput.model)); end

    fprintf('sample %d/%d  obj=%.2f  t=%.2fs\n', n, n_n, obj_val(n), time_real3(n));
end

toc
