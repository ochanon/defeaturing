function [error_Linf, error_W1inf] = error_Linf_in_patches(geometry1, space1, u1, patches1, ...
                                            space2, u2, patches2, n_eval)

    if nargin < 8
        n_eval = 1000;
        if nargin < 7
            patches2 = 1:space1.npatch;
        end
    end
    
    error_Linf = 0;
    error_W1inf = 0;

    for ipatch = 1:length(patches1)
        patch1 = patches1(ipatch);
        patch2 = patches2(ipatch);
        err_dofs = u1(space1.gnum{patch1})-u2(space2.gnum{patch2});

        space_patch = space1.sp_patch{patch1};
        geometry_patch = geometry1(patch1);
        
        % Evaluate solution uh at parametric points on this patch
        vals = sp_eval(err_dofs, space_patch, geometry_patch, n_eval, {'value', 'gradient'});
        err_vals = vals{1};
        mag_grad_err_vals = squeeze(sqrt(sum(vals{2}.^2, 1)));
        
        % Compute maximum absolute value on this patch
        patch_max = max(abs(err_vals(:)));
        patch_mag_grad_max = max(abs(mag_grad_err_vals(:)));
        
        % Update global maximum if needed
        if patch_max > error_Linf
            error_Linf = patch_max;
        end
        if patch_mag_grad_max > error_W1inf
            error_W1inf = patch_mag_grad_max;
        end
    end

end

