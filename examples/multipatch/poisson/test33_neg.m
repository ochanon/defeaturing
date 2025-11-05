clear
close all
clc

% -- Test reproducing [BCV2022], Section 6.2.2, geometry \Omega_\varepsilon^2 --

%% Set problem data
epsilon_values = 1e-2 ./ 2.^(0:6);

filename = 'results/test33_neg';
saveIt = true;
plotIt = true;

problem_data.c_diff = @(x, y, z) ones(size(x));
problem_data.g = @(x, y, z, ind) zeros(size(x));
problem_data.f = @(x, y, z) 10 * cos(3 * pi * x) .* sin(5 * pi * y) .* sin(7 * pi * z); 
problem_data.h = @(x, y, z, ind) zeros(size(x));

[problem_data, problem_data_0] = set_boundary_conditions(problem_data);
defeaturing_data = set_defeaturing_data(problem_data);

method_data.degree = [3 3 3];
method_data.regularity = [2 2 2];
method_data.nsub = [8 8 8];
method_data.nquad = [5 5 5];


%% Main
number_of_epsilons = numel(epsilon_values);
error_H1s = zeros(1, number_of_epsilons);
error_H1s_boundary_representation = zeros(1, number_of_epsilons);
estimator_H1s = zeros(1, number_of_epsilons);
measure_of_gamma = zeros(1, number_of_epsilons);
norm_of_u = zeros(1, number_of_epsilons);
relative_error_H1s = zeros(1, number_of_epsilons);

error_Linf = zeros(1, number_of_epsilons);
estimator_Linf = zeros(1, number_of_epsilons);
error_W1inf = zeros(1, number_of_epsilons);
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
    loglog(epsilon_values, error_H1s, '+-r', epsilon_values, estimator_H1s, '+-m', epsilon_values, epsilon_values.^(5/2), 'k:', ...
           epsilon_values, error_W1inf, '+-r', epsilon_values, estimator_W1inf, '+-m', ...
           epsilon_values, error_Linf, '+-b', epsilon_values, estimator_Linf, '+-c');
    grid on
    legend('Error H1s', 'Estimator H1s', '\epsilon^{5/2}', 'Error W1inf', 'Estimator W1inf', 'Error Linf', 'Estimator Linf', 'Location', 'northwest')
    if saveIt
        saveas(fig, filename);
    end

    fig = figure;
    loglog(epsilon_values, estimator_H1s./error_Linf, 'r', epsilon_values, estimator_Linf./error_Linf, 'b', epsilon_values, error_W1inf./estimator_W1inf, 'k', epsilon_values, estimator_H1s./error_H1s, 'r:');
    grid on
    legend('Efficiency Linf estimator H1s', 'Efficiency Linf estimator Linf', 'Efficiency W1inf estimator W1inf', 'Efficiency H1s estimator H1s')
    if saveIt
        saveas(fig, [filename, '_eff']);
    end
end


%% Auxiliary functions
function [srf_0, srf, srf_F] = build_geometry(epsilon)
    extension_factor = 4;

    srf_0(1) = nrb4surf ([0, 1 - epsilon], [1 - epsilon, 1 - epsilon], [0, 1], [1 - epsilon, 1]);
    srf_0(1) = nrbextrude(srf_0(1), [0, 0, epsilon]);
    srf_0(1) = nrbkntins(srf_0(1), {1 - extension_factor * epsilon / (2 * (1 - epsilon)), 0.5, []});
    
    srf_0(2) = nrb4surf ([1 - epsilon, 1 - epsilon], [1, 1 - epsilon], [1 - epsilon, 1], [1, 1]);
    srf_0(2) = nrbextrude(srf_0(2), [0, 0, epsilon]);
    srf_0(2) = nrbkntins(srf_0(2), {0.5, 0.5, []});
    
    srf_0(3) = nrb4surf ([0, 0], [1 - epsilon, 0], [0, 1 - epsilon], [1 - epsilon, 1 - epsilon]);
    srf_0(3) = nrbextrude(srf_0(3), [0, 0, epsilon]);
    srf_0(3) = nrbkntins(srf_0(3), {1 - extension_factor * epsilon / (2 * (1 - epsilon)), ...
                                    1 - extension_factor * epsilon / (2 * (1 - epsilon)), []});
    
    srf_0(4) = nrb4surf ([1 - epsilon, 0], [1, 0], [1 - epsilon, 1 - epsilon], [1, 1 - epsilon]);
    srf_0(4) = nrbextrude(srf_0(4), [0, 0, epsilon]);
    srf_0(4) = nrbkntins(srf_0(4), {0.5, 1 - extension_factor * epsilon / (2 * (1 - epsilon)), []});
    
    srf_0(5:8) = srf_0(1:4);
    
    for ii = 5:8
        srf_0(ii).coefs(3,:,:,:) = srf_0(ii).coefs(3,:,:,:) * (1 / epsilon - 1) + epsilon;
        srf_0(ii) = nrbkntins(srf_0(ii), {[], [], extension_factor * epsilon / (2 * (1 - epsilon))});
    end
    
    for ii = 1:4
        srf_0(ii) = nrbkntins(srf_0(ii), {[], [], 0.5});
    end
    
    srf = srf_0([1, 3:8]);
    srf_F = srf_0(2);
end

function [problem_data, problem_data_0] = set_boundary_conditions(problem_data)
    problem_data_0 = problem_data;
    
    % Exact problem
    problem_data.nmnn_sides = [1:5 7 8 10:19 21 22 24];
    problem_data.drchlt_sides = [6 9 20 23];

    % Simplified problem
    problem_data_0.nmnn_sides = [1:7 9 10 12:19 21 22 24]; 
    problem_data_0.drchlt_sides = [8 11 20 23]; 
end

function defeaturing_data = set_defeaturing_data(problem_data)
    defeaturing_data.omega_star_patches_in_omega0 = [1, 3:8];

    defeaturing_data.gamma_n_sides_in_omega = [2 10 17]; 
    defeaturing_data.gamma_n_sides_in_omega0.patch = [1 4 6];
    defeaturing_data.gamma_n_sides_in_omega0.local_side_in_patch = [2 4 5];

    defeaturing_data = decompose_into_single_defeaturing_terms(defeaturing_data, problem_data);
end
