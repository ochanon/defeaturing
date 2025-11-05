clear
close all
clc

%% Set problem data
distances_from_dirichlet_boundary = 1e-2 ./ 2.^(-3:6); % 0.005; % 
feature_radius = 0.1; 

filename = 'results/test14_neg';
saveIt = true;
plotIt = true;

problem_data.c_diff = @(x, y) ones(size(x));
problem_data.g = @(x, y, ind) zeros(size(x));
problem_data.f = @(x, y) ones(size(x)); 
problem_data.h = @(x, y, ind) zeros(size(x));

[problem_data, problem_data_0] = set_boundary_conditions(problem_data);
defeaturing_data = set_defeaturing_data(problem_data);

method_data.degree = [3 3];
method_data.regularity = [2 2];
method_data.nsub = [32 32];
method_data.nquad = [5 5];


%% Main
number_of_iterations = numel(distances_from_dirichlet_boundary);
error_H1s = zeros(1, number_of_iterations);
error_H1s_boundary_representation = zeros(1, number_of_iterations);
estimator_H1s = zeros(1, number_of_iterations);
measure_of_gamma = zeros(1, number_of_iterations);

error_Linf = zeros(1, number_of_iterations);
error_W1inf = zeros(1, number_of_iterations);
estimator_Linf = zeros(1, number_of_iterations);
estimator_W1inf = zeros(1, number_of_iterations);

for iter = 1:number_of_iterations
    distance = distances_from_dirichlet_boundary(iter);
    fprintf('----- Distance from the Dirichlet boundary = %f -----\n', distance);
    
    % 1) BUILD GEOMETRY
    [srf_0, srf, srf_F] = build_geometry(distance, feature_radius);
    problem_data.geo_name = srf;
    problem_data_0.geo_name = srf_0;
    
    % 2) SOLVE THE EXACT PROBLEM
    [omega, msh, space, u] = mp_solve_laplace_generalized(problem_data, method_data);
    
    % 3) SOLVE THE DEFEATURED PROBLEM
    [omega_0, msh_0, space_0, u_0] = mp_solve_laplace_generalized(problem_data_0, method_data);
    
    % 4) COMPUTE THE H1s DEFEATURING ESTIMATOR
    [estimator_H1s(iter), measure_of_gamma(iter)] = estimate_defeaturing_error_H1s(defeaturing_data, msh_0, space_0, u_0);

    % 4b) COMPUTE THE H1s DEFEATURING ERROR
    error_H1s(iter) = defeaturing_error_H1s(msh_0, space_0, u_0, defeaturing_data.omega_star_patches_in_omega0, ...
                                            msh, space, u);
    error_H1s_boundary_representation(iter) = ...
        defeaturing_error_H1s_boundary_representation(defeaturing_data, msh, space, u, msh_0, space_0, u_0);

    % 4c) COMPUTE THE Linf DEFEATURING ERROR
    [error_Linf(iter), unused1, unused2, error_W1inf(iter)] = defeaturing_error_Linf(msh_0, space_0, u_0, omega_0, defeaturing_data.omega_star_patches_in_omega0, ...
                          msh, space, u);

    % 4d) COMPUTE THE Linf DEFEATURING ESTIMATOR
    estimator_Linf(iter) = estimator_H1s(iter) ./ max(abs(log(measure_of_gamma(iter))), lambertw(1));
    estimator_W1inf(iter) = estimator_H1s(iter) ./ measure_of_gamma(iter);
end


%% Display and save the results
if saveIt
    save(filename, 'distances_from_dirichlet_boundary', 'error_H1s', ...
        'error_H1s_boundary_representation', 'estimator_H1s', 'measure_of_gamma')
end
if plotIt
    fig = figure;
    loglog(distances_from_dirichlet_boundary, error_H1s, '+-r', ...
           distances_from_dirichlet_boundary, estimator_H1s, '+-m', ...
           distances_from_dirichlet_boundary, error_Linf, '+-b', ...
           distances_from_dirichlet_boundary, estimator_Linf, '+-c', ...
           distances_from_dirichlet_boundary, error_W1inf, '+-g');
    hold on
    loglog(distances_from_dirichlet_boundary, estimator_W1inf, '+-', 'Color', [0 0.5 0])
    grid on
    legend('Error H1s', 'Estimator H1s', 'Error Linf', 'Estimator Linf', 'Error W1inf', 'Estimator W1inf', 'Location', 'west')
    xlabel('Distance between the feature and \Gamma_D')
    if saveIt
        saveas(fig, filename);
    end

    fig = figure;
    loglog(distances_from_dirichlet_boundary, estimator_H1s./error_Linf, 'r', distances_from_dirichlet_boundary, error_Linf./estimator_Linf, 'b', distances_from_dirichlet_boundary, error_W1inf./estimator_W1inf, 'k', distances_from_dirichlet_boundary, estimator_H1s./error_H1s, 'r:');
    grid on
    legend('Efficiency Linf estimator H1s', 'Efficiency Linf estimator Linf', 'Efficiency W1inf estimator W1inf', 'Efficiency H1s estimator H1s')
    if saveIt
        saveas(fig, [filename, '_eff']);
    end
end


%% Auxiliary functions
function [srf_0, srf, srf_F] = build_geometry(distance, feature_radius)
    L = sqrt(2) * feature_radius / 4;
    extension_factor = 4; 

    srf_0(1) = nrbdegelev(nrbruled (nrbcirc(feature_radius, [0, -0.5 + feature_radius + distance], ...
                                    pi/4, 3*pi/4), nrbline([0.5, 0.5], [-0.5, 0.5])), [0, 1]);
    srf_0(2) = nrbdegelev(nrbruled (nrbcirc(feature_radius, [0, -0.5 + feature_radius + distance], ...
                                    3*pi/4, 5*pi/4), nrbline([-0.5, 0.5], [-0.5, -0.5])), [0, 1]);
    srf_0(3) = nrbdegelev(nrbruled (nrbcirc(feature_radius, [0, -0.5 + feature_radius + distance], ...
                                    5*pi/4, 7*pi/4), nrbline([-0.5, -0.5], [0.5, -0.5])), [0, 1]);
    srf_0(4) = nrbdegelev(nrbruled (nrbcirc(feature_radius, [0, -0.5 + feature_radius + distance], ...
                                    7*pi/4, 9*pi/4), nrbline([0.5, -0.5], [0.5, 0.5])), [0, 1]);
    for ii = 1:4
        srf_0(ii) = nrbkntins(srf_0(ii), {0.5, (extension_factor - 1) * feature_radius / (1 - feature_radius)});
    end
    srf_0(5) = nrbruled (nrbline([L, -0.5 + feature_radius + distance + L], [-L, -0.5 + feature_radius + distance + L]), ...
                         nrbcirc(feature_radius, [0, -0.5 + feature_radius + distance], pi/4, 3*pi/4));
    srf_0(6) = nrbruled (nrbline([-L, -0.5 + feature_radius + distance + L], [-L, -0.5 + feature_radius + distance - L]), ...
                         nrbcirc(feature_radius, [0, -0.5 + feature_radius + distance], 3*pi/4, 5*pi/4));
    srf_0(7) = nrbruled (nrbline([-L, -0.5 + feature_radius + distance - L], [L, -0.5 + feature_radius + distance - L]), ...
                         nrbcirc(feature_radius, [0, -0.5+feature_radius+distance], 5*pi/4, 7*pi/4));
    srf_0(8) = nrbruled (nrbline([L, -0.5 + feature_radius + distance - L], [L, -0.5 + feature_radius + distance + L]), ...
                         nrbcirc(feature_radius, [0, -0.5 + feature_radius + distance], 7*pi/4, 9*pi/4));
    for ii = 5:8
        srf_0(ii) = nrbkntins(srf_0(ii), {0.5, 0.5});
    end
    srf_0(9) = nrbdegelev(nrb4surf([-L, -0.5 + feature_radius + distance - L], [L, -0.5 + feature_radius + distance - L], ...
                                   [-L, -0.5 + feature_radius + distance + L], [L, -0.5 + feature_radius + distance + L]), [1 1]);
    srf_0(9) = nrbkntins(srf_0(9), {0.5, 0.5});
    
    srf = srf_0(1:4);
    srf_F = srf_0(5:9);
end

function [problem_data, problem_data_0] = set_boundary_conditions(problem_data)
    problem_data_0 = problem_data;
    
    % Exact problem
    problem_data.nmnn_sides = [1 3 5 7];
    problem_data.drchlt_sides = [2 4 6 8];

    % Simplified problem
    problem_data_0.nmnn_sides = [];
    problem_data_0.drchlt_sides = 1:4;
end

function defeaturing_data = set_defeaturing_data(problem_data)
    defeaturing_data.omega_star_patches_in_omega0 = 1:4;

    defeaturing_data.gamma_n_sides_in_omega = [1 3 5 7];
    defeaturing_data.gamma_n_sides_in_omega0.patch = 1:4;
    defeaturing_data.gamma_n_sides_in_omega0.local_side_in_patch = [3 3 3 3];

    defeaturing_data = decompose_into_single_defeaturing_terms(defeaturing_data, problem_data);
end
