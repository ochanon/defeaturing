clear
close all
clc

% -- Test reproducing [BCV2022], Section 6.2.1, geometry \Omega_\varepsilon^1 --

%% Set problem data
epsilon_values = 1e-2 ./ 2.^(0:6);

filename = 'results/test16_neg';
saveIt = true;
plotIt = true;

problem_data.c_diff = @(x, y) ones(size(x));
problem_data.g = @(x, y, ind) zeros(size(x));
problem_data.f = @(x, y) 10 * cos(3 * pi * x) .* sin(5 * pi * y); 
problem_data.h = @(x, y, ind) zeros(size(x));

[problem_data, problem_data_0] = set_boundary_conditions(problem_data);
defeaturing_data = set_defeaturing_data(problem_data);

method_data.degree = [3 3];
method_data.regularity = [2 2];
method_data.nsub = [32 32];
method_data.nquad = [5 5];


%% Main
number_of_epsilons = numel(epsilon_values);
error_H1s = zeros(1, number_of_epsilons);
error_H1s_boundary_representation = zeros(1, number_of_epsilons);
estimator_H1s = zeros(1, number_of_epsilons);
measure_of_gamma = zeros(1, number_of_epsilons);
norm_of_u = zeros(1, number_of_epsilons);
relative_error_H1s = zeros(1, number_of_epsilons);

error_Linf = zeros(1, number_of_epsilons);
error_W1inf = zeros(1, number_of_epsilons);
estimator_Linf = zeros(1, number_of_epsilons);
estimator_W1inf = zeros(1, number_of_epsilons);

for iter = 1:number_of_epsilons
    epsilon = epsilon_values(iter);
    fprintf('----- epsilon = %f -----\n', epsilon);
    
    % 1) BUILD GEOMETRY
    [srf_0, srf, srf_F] = build_geometry(epsilon);
    problem_data.geo_name = srf;
    problem_data_0.geo_name = srf_0;
    
    % 2) SOLVE THE EXACT PROBLEM
    [omega, msh, space, u] = mp_solve_laplace_generalized(problem_data, method_data);
    
    % 3) SOLVE THE DEFEATURED PROBLEM
    [omega_0, msh_0, space_0, u_0] = mp_solve_laplace_generalized(problem_data_0, method_data);
    
    % 4a) COMPUTE THE H1s DEFEATURING ESTIMATOR
    [estimator_H1s(iter), measure_of_gamma(iter)] = estimate_defeaturing_error_H1s(defeaturing_data, msh_0, space_0, u_0);

    % 4b) COMPUTE THE H1s DEFEATURING ERROR
    error_H1s(iter) = defeaturing_error_H1s(msh_0, space_0, u_0, defeaturing_data.omega_star_patches_in_omega0, ...
                                            msh, space, u);
    error_H1s_boundary_representation(iter) = ...
        defeaturing_error_H1s_boundary_representation(defeaturing_data, msh, space, u, msh_0, space_0, u_0);

    norm_of_u(iter) = error_H1s_in_patches(msh, space, u, 1:msh.npatch, ...
                                           msh, space, zeros(size(u)));
    relative_error_H1s(iter) = error_H1s(iter) / norm_of_u(iter);

    % 4c) COMPUTE THE Linf DEFEATURING ERROR
    [error_Linf(iter), unused1, unused2, error_W1inf(iter)] = defeaturing_error_Linf(msh_0, space_0, u_0, omega_0, defeaturing_data.omega_star_patches_in_omega0, ...
                          msh, space, u);

    % 4d) COMPUTE THE Linf DEFEATURING ESTIMATOR
    estimator_Linf(iter) = estimator_H1s(iter) ./ max(abs(log(measure_of_gamma(iter))), lambertw(1));
    estimator_W1inf(iter) = estimator_H1s(iter) ./ measure_of_gamma(iter);
end


%% Display and save the results
if saveIt
    save(filename, 'epsilon_values', 'error_H1s', 'error_H1s_boundary_representation', ...
        'estimator_H1s', 'measure_of_gamma', 'norm_of_u', 'relative_error_H1s', ...
        'error_Linf', 'error_W1inf', 'estimator_W1inf', 'estimator_Linf')
end
if plotIt
    fig = figure;
    loglog(epsilon_values, error_H1s, '+-r', epsilon_values, estimator_H1s, '+-m', ...
           epsilon_values, error_Linf, '+-b', epsilon_values, estimator_Linf, '+-c', ...
           epsilon_values, error_W1inf, '+-g');
    hold on
    loglog(epsilon_values, estimator_W1inf, '+-', 'Color', [0 0.5 0])
    loglog(epsilon_values, epsilon_values, 'k:')
    grid on
    legend('Error H1s', 'Estimator H1s', 'Error Linf', 'Estimator Linf', 'Error W1inf', 'Estimator W1inf', '\epsilon', 'Location', 'northwest')
    if saveIt
        saveas(fig, filename);
    end

    fig = figure;
    loglog(epsilon_values, estimator_H1s./error_Linf, 'r', epsilon_values, error_Linf./estimator_Linf, 'b', epsilon_values, error_W1inf./estimator_W1inf, 'k', epsilon_values, estimator_H1s./error_H1s, 'r:');
    grid on
    legend('Efficiency Linf estimator H1s', 'Efficiency Linf estimator Linf', 'Efficiency W1inf estimator W1inf', 'Efficiency H1s estimator H1s')
    if saveIt
        saveas(fig, [filename, '_eff']);
    end
end


%% Auxiliary functions
function [srf_0, srf, srf_F] = build_geometry(epsilon)
    s = epsilon/(2*sqrt(2));
    extension_factor = 4;

    srf_0(1) = nrbdegelev(nrbsquare([0.5-s, 1-s], 2*s, s), [1,1]);
    srf_0(1) = nrbkntins(srf_0(1), {0.5, 0.5});
    
    crv1 = nrbline([0.5-s, 1], [0.5-s, 1-s]);
    crv2 = nrbcirc(epsilon, [0.5, 1], pi, 5*pi/4);
    srf_0(2) = nrbdegelev(nrbruled(crv1, crv2), [0,1]);
    srf_0(2) = nrbkntins(srf_0(2), {0.5, 0.5});
    
    crv1 = nrbline([0.5-s, 1-s], [0.5+s, 1-s]);
    crv2 = nrbcirc(epsilon, [0.5, 1], 5*pi/4, 7*pi/4);
    srf_0(3) = nrbdegelev(nrbruled(crv1, crv2), [0,1]);
    srf_0(3) = nrbkntins(srf_0(3), {0.5, 0.5});
    
    crv1 = nrbline([0.5+s, 1-s], [0.5+s, 1]);
    crv2 = nrbcirc(epsilon, [0.5, 1], -pi/4, 0);
    srf_0(4) = nrbdegelev(nrbruled(crv1, crv2), [0,1]);
    srf_0(4) = nrbkntins(srf_0(4), {0.5, 0.5});
    
    crv1 = nrbcirc(epsilon, [0.5, 1], pi, 5*pi/4);
    crv2 = nrbline([0, 1], [0, 0]);
    srf_0(5) = nrbdegelev(nrbruled(crv1, crv2), [0,1]);
    srf_0(5) = nrbkntins(srf_0(5), {0.5, (extension_factor - 1) * epsilon / (1 - epsilon)});
    
    crv1 = nrbcirc(epsilon, [0.5, 1], 5*pi/4, 7*pi/4);
    crv2 = nrbline([0, 0], [1, 0]);
    srf_0(6) = nrbdegelev(nrbruled(crv1, crv2), [0,1]);
    srf_0(6) = nrbkntins(srf_0(6), {0.5, (extension_factor - 1) * epsilon / (1 - epsilon)});
    
    crv1 = nrbcirc(epsilon, [0.5, 1], -pi/4, 0);
    crv2 = nrbline([1, 0], [1, 1]);
    srf_0(7) = nrbdegelev(nrbruled(crv1, crv2), [0,1]);
    srf_0(7) = nrbkntins(srf_0(7), {0.5, (extension_factor - 1) * epsilon / (1 - epsilon)});
    
    srf_F = srf_0(1:4);
    srf = srf_0(5:7);
end

function [problem_data, problem_data_0] = set_boundary_conditions(problem_data)
    problem_data_0 = problem_data;
    
    % Exact problem
    problem_data.nmnn_sides = [1 2 4 6 7];
    problem_data.drchlt_sides = [3 5 8];

    % Simplified problem
    problem_data_0.nmnn_sides = [1 2 3 4 7];
    problem_data_0.drchlt_sides = [5 6 8];
end

function defeaturing_data = set_defeaturing_data(problem_data)
    defeaturing_data.omega_star_patches_in_omega0 = 5:7;

    defeaturing_data.gamma_n_sides_in_omega = [2 4 7];
    defeaturing_data.gamma_n_sides_in_omega0.patch = 5:7;
    defeaturing_data.gamma_n_sides_in_omega0.local_side_in_patch = [3 3 3];

    defeaturing_data = decompose_into_single_defeaturing_terms(defeaturing_data, problem_data);
end
