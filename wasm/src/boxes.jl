using HomotopyContinuation.ModelKit: CDisk, up, l1
@static if HomotopyContinuation.EXTENDED_TRACKING
    using HomotopyContinuation.ModelKit: DDDisk, ddup, dd_l1, ComplexDF64, ComplexQD, Float64x2
end

# The interval interpreters and the tracker use the same instructions
# and coefficient ordering, including dynamically parsed systems.
function proof_workspace(n, F)
    tapes = ModelKit.build_tapes(F.cache, Vector{CDisk})
    return @static if HomotopyContinuation.EXTENDED_TRACKING
        tapes_dd = ModelKit.build_tapes(F.cache, Vector{DDDisk})
        (;
            F, tapes,
            x = zeros(ComplexF64, n), xb = zeros(CDisk, n),
            matrix = zeros(ComplexF64, n, n), lu = HomotopyContinuation.SplitLU(n),
            rhs = zeros(ComplexF64, n), column = zeros(ComplexF64, n),
            inverse = zeros(ComplexF64, n, n), jac = zeros(CDisk, n, n),
            values = zeros(CDisk, n),
            tapes_dd,
            xdd = zeros(ComplexDF64, n), xdd_real = zeros(ComplexDF64, n),
            xddb = zeros(DDDisk, n),
            u_dd = zeros(ComplexDF64, n),
            matrix_dd = zeros(ComplexDF64, n, n),
            lu_dd = HomotopyContinuation.ExtendedLU{ComplexDF64}(n),
            rhs_dd = zeros(ComplexDF64, n), column_dd = zeros(ComplexDF64, n),
            inverse_dd = zeros(ComplexDF64, n, n),
            jac_dd = zeros(DDDisk, n, n),
            values_dd = zeros(DDDisk, n),
            deltas_dd = zeros(Float64, n),
        )
    else
        (;
            F, tapes,
            x = zeros(ComplexF64, n), xb = zeros(CDisk, n),
            matrix = zeros(ComplexF64, n, n), lu = HomotopyContinuation.SplitLU(n),
            rhs = zeros(ComplexF64, n), column = zeros(ComplexF64, n),
            inverse = zeros(ComplexF64, n, n), jac = zeros(CDisk, n, n),
            values = zeros(CDisk, n),
        )
    end
end

function factor_jacobian!(w, x, coefficients)
    ModelKit.jacobian!(w.matrix, w.F, x, coefficients)
    all(isfinite, w.matrix) || return false
    HomotopyContinuation.factorize!(w.lu, w.matrix)
    return HomotopyContinuation.LinearAlgebra.issuccess(w.lu)
end

# For a square complex box X, bound the real infinity norm of I - C J(X).
# Strict contraction and containment in the interior prove a unique zero.
# Scalar products keep BLAS out of this fixed-radius check.
function certify_box!(w, coefficients, radius)
    x = w.x
    n = length(x)
    factor_jacobian!(w, x, coefficients) || return false
    for j in 1:n
        fill!(w.rhs, 0)
        w.rhs[j] = 1
        HomotopyContinuation.LinearAlgebra.ldiv!(w.column, w.lu, w.rhs)
        for i in 1:n
            w.inverse[i, j] = w.column[i]
        end
        w.xb[j] = CDisk(x[j])
    end
    ModelKit.execute!(w.values, w.tapes.eval, w.xb, coefficients)
    for j in 1:n
        w.xb[j] = CDisk(x[j], radius)
    end
    ModelKit.evaluate_and_jacobian!(nothing, w.jac, w.tapes, w.xb, coefficients)
    for i in 1:n
        correction = zero(CDisk)
        norm = 0.0
        for j in 1:n
            correction += CDisk(w.inverse[i, j]) * w.values[j]
            m = CDisk(Float64(i == j))
            for k in 1:n
                m -= CDisk(w.inverse[i, k]) * w.jac[k, j]
            end
            norm = up(norm + up(l1(m.m) + 2m.r))
        end
        delta = up(max(abs(real(correction.m)), abs(imag(correction.m))) + correction.r)
        norm < 1 && up(delta + up(norm * radius)) < radius || return false
    end
    return true
end

struct ProofBox
    center::Vector{ComplexF64}
    radius::Float64
    real_status::Int32 # -1 unknown, 0 nonreal, 1 real
end

@static if HomotopyContinuation.EXTENDED_TRACKING
    @inline function _dd_isfinite(z::ComplexDF64)
        rh, rl = real(z)._limbs
        ih, il = imag(z)._limbs
        isfinite(rh) && isfinite(rl) && isfinite(ih) && isfinite(il)
    end

    function factor_jacobian_dd!(w, x, coefficients)
        ModelKit.jacobian!(w.matrix_dd, w.F, x, coefficients)
        for v in w.matrix_dd
            _dd_isfinite(v) || return false
        end
        HomotopyContinuation.factorize!(w.lu_dd, w.matrix_dd)
        HomotopyContinuation.LinearAlgebra.issuccess(w.lu_dd)
    end

    # Double-double ball Krawczyk with adaptive ε-inflation around `xdd`.
    # Returns the certified DD box radius (> 0.0) on success, or 0.0 on failure.
    function certify_box_dd!(w, coefficients, xdd, size_dd)
        n = length(xdd)
        factor_jacobian_dd!(w, xdd, coefficients) || return 0.0
        for j in 1:n
            fill!(w.rhs_dd, zero(ComplexDF64))
            w.rhs_dd[j] = one(ComplexDF64)
            HomotopyContinuation.LinearAlgebra.ldiv!(w.column_dd, w.lu_dd, w.rhs_dd)
            for i in 1:n
                v = w.column_dd[i]
                _dd_isfinite(v) || return 0.0
                w.inverse_dd[i, j] = v
            end
            w.xddb[j] = DDDisk(xdd[j])
        end
        ModelKit.execute!(w.values_dd, w.tapes_dd.eval, w.xddb, coefficients)
        delta_max = 0.0
        for i in 1:n
            corr = zero(DDDisk)
            for j in 1:n
                corr += DDDisk(w.inverse_dd[i, j]) * w.values_dd[j]
            end
            isfinite(corr) || return 0.0
            di = ddup(max(abs(corr.rh) + abs(corr.rl), abs(corr.ih) + abs(corr.il)) + corr.r)
            isfinite(di) || return 0.0
            w.deltas_dd[i] = di
            di > delta_max && (delta_max = di)
        end
        radius = max(4.0 * delta_max, 1.0e-26 * size_dd)
        for _ in 1:6
            (isfinite(radius) && radius > 0.0) || return 0.0
            for j in 1:n
                rh, rl = real(xdd[j])._limbs
                ih, il = imag(xdd[j])._limbs
                w.xddb[j] = DDDisk(rh, rl, ih, il, radius)
            end
            ModelKit.evaluate_and_jacobian!(nothing, w.jac_dd, w.tapes_dd, w.xddb, coefficients)
            max_norm = 0.0
            all_ok = true
            for i in 1:n
                norm = 0.0
                for j in 1:n
                    m = DDDisk(Float64(i == j))
                    for k in 1:n
                        m -= DDDisk(w.inverse_dd[i, k]) * w.jac_dd[k, j]
                    end
                    if !isfinite(m)
                        all_ok = false
                        max_norm = Inf
                        break
                    end
                    norm = ddup(norm + ddup(dd_l1(m) + 2.0 * m.r))
                end
                isfinite(max_norm) || break
                norm > max_norm && (max_norm = norm)
                if !(norm < 1.0 && ddup(w.deltas_dd[i] + ddup(norm * radius)) < radius)
                    all_ok = false
                end
            end
            all_ok && return radius
            if isfinite(max_norm) && max_norm < 0.9
                next_r = max(4.0 * radius, 2.0 * delta_max / (1.0 - max_norm))
                next_r > radius || return 0.0
                radius = next_r
            else
                floor_r = max(2.0 * delta_max, 1.0e-30 * size_dd)
                next_r = max(floor_r, 0.0625 * radius)
                next_r < radius || return 0.0
                radius = next_r
            end
        end
        0.0
    end

    function _export_dd_box!(w, xdd, r_dd, real_status_override)
        max_shift = 0.0
        proven_nonreal = false
        for j in eachindex(xdd)
            z = xdd[j]
            c = ComplexF64(z)
            w.x[j] = c
            Δ = z - ComplexDF64(c)
            drh, drl = real(Δ)._limbs
            dih, dil = imag(Δ)._limbs
            max_shift = max(max_shift, ddup(max(abs(drh) + abs(drl), abs(dih) + abs(dil))))
            if real_status_override < 0
                ih, il = imag(z)._limbs
                im_lb = (abs(ih) - abs(il)) * (1.0 - 1.0e-14)
                im_lb > ddup(r_dd) && (proven_nonreal = true)
            end
        end
        export_r = ddup(r_dd + max_shift)
        (isfinite(export_r) && export_r > 0.0) || return nothing
        rs = real_status_override >= 0 ? Int32(real_status_override) : Int32(proven_nonreal ? 0 : -1)
        ProofBox(copy(w.x), export_r, rs)
    end

    function check_box_dd!(w, coefficients, point, x_ext)
        n = length(point)
        if x_ext isa Vector{ComplexDF64} && length(x_ext) == n
            for j in 1:n
                w.xdd[j] = x_ext[j]
            end
        elseif x_ext isa Vector{ComplexQD} && length(x_ext) == n
            for j in 1:n
                z = x_ext[j]
                r1, r2, _, _ = real(z)._limbs
                i1, i2, _, _ = imag(z)._limbs
                w.xdd[j] = ComplexDF64(Float64x2((r1, r2)), Float64x2((i1, i2)))
            end
        else
            size_pt = 1.0
            for j in 1:n
                z = point[j]
                w.xdd[j] = ComplexDF64(z)
                size_pt = max(size_pt, abs(real(z)), abs(imag(z)))
            end
            # Up to 3 guarded DD Newton steps when certifying a Float64-only point.
            for _ in 1:3
                ModelKit.evaluate_and_jacobian!(w.u_dd, w.matrix_dd, w.F, w.xdd, coefficients)
                ok = true
                for v in w.u_dd
                    _dd_isfinite(v) || (ok = false; break)
                end
                ok || break
                for v in w.matrix_dd
                    _dd_isfinite(v) || (ok = false; break)
                end
                ok || break
                HomotopyContinuation.factorize!(w.lu_dd, w.matrix_dd)
                HomotopyContinuation.LinearAlgebra.issuccess(w.lu_dd) || break
                HomotopyContinuation.LinearAlgebra.ldiv!(w.column_dd, w.lu_dd, w.u_dd)
                step_norm = 0.0
                for j in 1:n
                    dz = w.column_dd[j]
                    if !_dd_isfinite(dz)
                        ok = false
                        break
                    end
                    step_norm = max(step_norm, abs(ComplexF64(dz)))
                end
                (ok && step_norm <= 1.0e-4 * size_pt) || break
                for j in 1:n
                    w.xdd[j] = w.xdd[j] - w.column_dd[j]
                end
                step_norm <= 1.0e-29 * size_pt && break
            end
        end

        size_dd = 1.0
        imax_dd = 0.0
        for j in 1:n
            z = w.xdd[j]
            _dd_isfinite(z) || return ProofBox(point, 0.0, Int32(-1))
            rh, rl = real(z)._limbs
            ih, il = imag(z)._limbs
            size_dd = max(size_dd, abs(rh) + abs(rl), abs(ih) + abs(il))
            imax_dd = max(imax_dd, abs(ih) + abs(il))
        end

        if all(isreal, coefficients) && imax_dd <= 1.0e-12 * size_dd
            for j in 1:n
                w.xdd_real[j] = ComplexDF64(real(w.xdd[j]), zero(Float64x2))
            end
            r_dd = certify_box_dd!(w, coefficients, w.xdd_real, size_dd)
            if r_dd > 0.0
                box = _export_dd_box!(w, w.xdd_real, r_dd, 1)
                box !== nothing && return box
            end
        end

        r_dd = certify_box_dd!(w, coefficients, w.xdd, size_dd)
        if r_dd > 0.0
            box = _export_dd_box!(w, w.xdd, r_dd, -1)
            box !== nothing && return box
        end
        ProofBox(point, 0.0, Int32(-1))
    end
end

function check_box!(w, coefficients, point, x_ext = nothing)
    size = 1.0
    imax = 0.0
    for z in point
        isfinite(z) || return ProofBox(point, 0.0, Int32(-1))
        size = max(size, abs(real(z)), abs(imag(z)))
        imax = max(imax, abs(imag(z)))
    end
    radius = 1.0e-12 * size
    real_center = imax < 0.25radius && all(isreal, coefficients)
    for j in eachindex(point)
        w.x[j] = real_center ? complex(real(point[j])) : point[j]
    end
    if certify_box!(w, coefficients, radius)
        return ProofBox(copy(w.x), radius, Int32(real_center ? 1 : imax > radius ? 0 : -1))
    end
    @static if HomotopyContinuation.EXTENDED_TRACKING
        return check_box_dd!(w, coefficients, point, x_ext)
    else
        return ProofBox(point, 0.0, Int32(-1))
    end
end

function separate(a::ProofBox, b::ProofBox)
    gap = 2 * (a.radius + b.radius)
    for i in eachindex(a.center)
        d = a.center[i] - b.center[i]
        max(abs(real(d)), abs(imag(d))) > gap && return true
    end
    return false
end
