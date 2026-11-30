"""
    inflation_factor(m::LinearMixedModel, blups=ranef(m), resids=residuals(m)))

Compute how much the standard deviation of the BLUPs/conditional modes and residuals
needs to be inflated in order to match the (restricted) maximum-likelihood estimate.

Due to the shrinkage associated with the random effects in a mixed model, the
variance of the conditional modes / BLUPs / random intercepts and slopes is less
than the variance estimated by the model and displayed in the model summary or
via `MixedModels.VarCorr`. This shrinkage also impacts the observational level
residuals. To compensate for this, the resampled residuals and groups need to be
scale-inflated so that their standard deviation matches that of the estimates in
the original model.

The factor for scale inflation is returned as a `Vector` of inflation factors
for each of the random-effect strata (blocking variables) and the observation-level
variability. The factor is on the standard deviation scale. For each random-effects
term, the factor is the matrix ``A = L_R L_S^{-1}``, where ``L_R`` is the lower
Cholesky factor of the estimated covariance matrix of the random effects and
``L_S`` is the lower Cholesky factor of the empirical covariance matrix of the
BLUPs (Carpenter, Goldstein & Rasbash, 2003, Section 3.2). Premultiplying the
BLUPs (stored as columns) by ``A`` thus yields values whose empirical covariance
matches the estimated covariance. For the observation level, the factor is the
ratio of the estimated residual standard deviation to the empirical standard
deviation of the residuals.

!!! warning
    For singular or nearly singular fits, the empirical covariance matrix of the
    BLUPs can have lower rank than the estimated covariance matrix. No inflation
    factor can then restore the missing variance and a warning is emitted. A
    rank-deficient empirical covariance matrix is nudged to full rank so that a
    factor can still be computed.

# Reference
Carpenter, J.R., Goldstein, H. and Rasbash, J. (2003).
A novel bootstrap procedure for assessing the relationship between class size and achievement.
Journal of the Royal Statistical Society: Series C (Applied Statistics), 52: 431-443.
https://doi.org/10.1111/1467-9876.00415
"""
function inflation_factor(m::LinearMixedModel, blups=ranef(m), resids=residuals(m))
    σ = sdest(m)
    σres = std(resids; corrected=false)
    inflation = map(zip(m.reterms, blups, fnames(m))) do (trm, re, fname)
        λmle = trm.λ * σ                              # L_R in CGR

        cov_emp = StatsBase.cov(re'; corrected=false)
        _check_inflation_rank(fname, λmle, cov_emp)

        chol = cholesky(cov_emp, RowMaximum(); check=false, tol=10^-5)

        # nudge rank-deficient empirical covariance matrices to full rank
        while chol.rank != size(cov_emp, 1)
            idx = chol.p[(chol.rank + 1):end]
            cov_emp[idx, idx] .+= 1e-6
            chol = cholesky(cov_emp, RowMaximum(); check=false, tol=10^-5)
        end

        λemp = cholesky(Symmetric(cov_emp)).L        # L_S in CGR

        # BLUPs are stored as columns, so we premultiply by L_R * L_S⁻¹
        return Matrix(λmle) / λemp
    end
    return [inflation; σ / σres]
end

"""
    _check_inflation_rank(fname, λmle, cov_emp; rtol=sqrt(eps(eltype(cov_emp))))

Warn if the empirical covariance of the BLUPs has lower rank than the estimated
covariance of the random effects.

No linear map can restore variance in directions where the BLUPs have none,
so in this case the inflated BLUPs cannot reproduce the estimated covariance.
"""
function _check_inflation_rank(fname, λmle, cov_emp; rtol=sqrt(eps(eltype(cov_emp))))
    # XXX Can we take advantage of structure to make the rank check more efficient?
    rank_mle = rank(Matrix(λmle); rtol)
    rank_emp = rank(Symmetric(cov_emp); rtol)
    if rank_emp < rank_mle
        @warn "The empirical covariance of the BLUPs for $(fname) has rank " *
              "$(rank_emp), less than the rank $(rank_mle) of the estimated " *
              "covariance. The inflated BLUPs cannot reproduce the estimated " *
              "covariance, so resampling will underestimate some variance " *
              "components. Consider simplifying the random-effects structure."
    end
    return nothing
end
