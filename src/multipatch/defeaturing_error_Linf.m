function [error_Linf, error_Linf_omega_star, error_Linf_Fp, error_W1inf, error_W1inf_omega_star, error_W1inf_Fp] = ...
    defeaturing_error_Linf(msh_0, space_0, u_0, srf_0, omega_star_patches_in_omega0, ...
                          msh, space, u, omega_star_patches_in_omega,...
                          msh_tildeFp, space_tildeFp, u_0tilde, srf_Fp, Fp_patches_in_tildeFp)

    if isempty(omega_star_patches_in_omega0)
        % Case of a positive feature, i.e. Omega^* = Omega_0
        omega_star_patches_in_omega0 = 1:msh_0.npatch;
    end
    if (nargin == 8 || isempty(omega_star_patches_in_omega))
        % Case of a negative feature, i.e. Omega^* = Omega
        omega_star_patches_in_omega = 1:msh.npatch;
    end
    if (nargin == 13 || (nargin == 14 && isempty(Fp_patches_in_tildeFp)))
        % Case of an extension of the positive part of a feature equal to the 
        % positive part of the feature itself, i.e. \tilde F_p = F_p
        Fp_patches_in_tildeFp = 1:msh_tildeFp.npatch;
    end
    
    [error_Linf_omega_star, error_W1inf_omega_star] = error_Linf_in_patches(srf_0, space_0, u_0, omega_star_patches_in_omega0, ...
                                                  space, u, omega_star_patches_in_omega);
    
    if nargin >= 10
        tildeFp_patches_in_omega = setdiff(1:msh.npatch, omega_star_patches_in_omega);
        Fp_patches_in_omega = tildeFp_patches_in_omega(Fp_patches_in_tildeFp);
        
        [error_Linf_Fp, error_W1inf_Fp] = error_Linf_in_patches(srf_Fp, space_tildeFp, u_0tilde, Fp_patches_in_tildeFp, ...
                                                space, u, Fp_patches_in_omega); 
    else 
        error_Linf_Fp = 0; error_W1inf_Fp = 0;
    end
    
    % Total defeaturing error
    error_Linf = max(error_Linf_omega_star, error_Linf_Fp);
    error_W1inf = max(error_W1inf_omega_star, error_W1inf_Fp);
end
