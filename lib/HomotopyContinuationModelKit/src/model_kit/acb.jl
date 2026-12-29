acb_op_call(op) = Symbol(:acb_, op_call(op), :!)

# Arity 0
acb_op_stop!(t, m) = nothing

# Branch-cut guards for Arb ball evaluation: a ball that touches a branch cut is not
# holomorphic throughout the box, so returning indeterminate prevents false Krawczyk
# certification across discontinuities.
@inline _acb_on_neg_real_cut(x) =
    Bool(Arblib.contains_zero(Arblib.imagref(x))) && !Bool(Arblib.is_positive(Arblib.realref(x)))

@inline function _acb_on_log1p_cut(x, tmp)
    Arblib.add!(tmp, x, 1)
    return _acb_on_neg_real_cut(tmp)
end

@inline function _acb_on_real_outer_unit_cut(x, tmp)
    Bool(Arblib.contains_zero(Arblib.imagref(x))) || return false
    a = Arblib.realref(tmp)
    Arblib.abs!(a, Arblib.realref(x))
    Arblib.sub!(a, a, 1)
    return !Bool(Arblib.is_negative(a))
end

@inline function _acb_on_imag_outer_unit_cut(x, tmp)
    Bool(Arblib.contains_zero(Arblib.realref(x))) || return false
    a = Arblib.realref(tmp)
    Arblib.abs!(a, Arblib.imagref(x))
    Arblib.sub!(a, a, 1)
    return !Bool(Arblib.is_negative(a))
end

@inline function _acb_on_acosh_cut(x, tmp)
    Bool(Arblib.contains_zero(Arblib.imagref(x))) || return false
    a = Arblib.realref(tmp)
    Arblib.sub!(a, Arblib.realref(x), 1)
    return !Bool(Arblib.is_positive(a))
end

let exprs = Expr[]
    # Arity 1 (single-valued / meromorphic direct Arblib calls)
    for f in (:cos, :cosh, :exp, :inv, :neg, :sin, :sinh, :sqr, :tan, :tanh, :expm1)
        opfn = Symbol(:acb_op_, f, :!)
        afn = Symbol(f, :!)
        push!(exprs, :(@noinline $opfn(t, x, m) = Arblib.$afn(t, x)))
    end
    # Arity 1 (branched operations: guard branch cuts before evaluating)
    for f in (:sqrt, :log)
        opfn = Symbol(:acb_op_, f, :!)
        afn = Symbol(f, :!)
        push!(
            exprs,
            quote
                @noinline function $opfn(t, x, m)
                    _acb_on_neg_real_cut(x) && return Arblib.indeterminate!(t)
                    return Arblib.$afn(t, x)
                end
            end,
        )
    end
    for f in (:asin, :acos, :atanh)
        opfn = Symbol(:acb_op_, f, :!)
        afn = Symbol(f, :!)
        push!(
            exprs,
            quote
                @noinline function $opfn(t, x, m)
                    _acb_on_real_outer_unit_cut(x, m[1]) && return Arblib.indeterminate!(t)
                    return Arblib.$afn(t, x)
                end
            end,
        )
    end
    for f in (:atan, :asinh)
        opfn = Symbol(:acb_op_, f, :!)
        afn = Symbol(f, :!)
        push!(
            exprs,
            quote
                @noinline function $opfn(t, x, m)
                    _acb_on_imag_outer_unit_cut(x, m[1]) && return Arblib.indeterminate!(t)
                    return Arblib.$afn(t, x)
                end
            end,
        )
    end
    # Arity 2
    for (opfn, afn) in (
            (:acb_op_add!, :add!), (:acb_op_div!, :div!), (:acb_op_mul!, :mul!),
            (:acb_op_sub!, :sub!), (:acb_op_pow_int!, :pow!),
        )
        push!(exprs, :(@noinline $opfn(t, x, y, m) = Arblib.$afn(t, x, y)))
    end
    # Arity 3
    for (opfn, f1, f2) in (
            (:acb_op_add3!, :add!, :add!),
            (:acb_op_mul3!, :mul!, :mul!),
            (:acb_op_muladd!, :mul!, :add!),
            (:acb_op_mulsub!, :mul!, :sub!),
        )
        push!(
            exprs,
            quote
                @noinline function $opfn(t, x, y, z, m)
                    Arblib.$f1(m[1], x, y)
                    return Arblib.$f2(t, m[1], z)
                end
            end,
        )
    end
    # Arity 4
    for (opfn, f1, f2, f3) in (
            (:acb_op_add4!, :add!, :add!, :add!),
            (:acb_op_mul4!, :mul!, :mul!, :mul!),
            (:acb_op_mulmuladd!, :mul!, :mul!, :add!),
            (:acb_op_mulmulsub!, :mul!, :mul!, :sub!),
        )
        push!(
            exprs,
            quote
                @noinline function $opfn(t, x, y, z, w, m)
                    Arblib.$f1(m[1], x, y)
                    Arblib.$f2(m[2], z, w)
                    return Arblib.$f3(t, m[1], m[2])
                end
            end,
        )
    end
    @eval begin
        $(exprs...)
    end
end

@noinline function acb_op_log1p!(t, x, m)
    _acb_on_log1p_cut(x, m[1]) && return Arblib.indeterminate!(t)
    return Arblib.log1p!(t, x)
end
@noinline function acb_op_acosh!(t, x, m)
    _acb_on_acosh_cut(x, m[1]) && return Arblib.indeterminate!(t)
    return Arblib.acosh!(t, x)
end
@noinline acb_op_identity!(t, x, m) = (t[] = x)
@noinline function acb_op_cb!(t, x, m)
    Arblib.sqr!(m[1], x)
    return Arblib.mul!(t, m[1], x)
end
@noinline function acb_op_invsqr!(t, x, m)
    Arblib.sqr!(m[1], x)
    return Arblib.inv!(t, m[1])
end
@noinline function acb_op_cbrt!(t, x, m)
    _acb_on_neg_real_cut(x) && return Arblib.indeterminate!(t)
    Arblib.one!(m[1])
    Arblib.div!(m[1], m[1], UInt(3))
    return Arblib.pow!(t, x, m[1])
end
@noinline function acb_op_pow!(t, x, y, m)
    if !(Bool(Arblib.is_int(y)) && Bool(Arblib.is_exact(y))) && _acb_on_neg_real_cut(x)
        return Arblib.indeterminate!(t)
    end
    return Arblib.pow!(t, x, y)
end
@noinline function acb_op_submul!(t, x, y, z, m)
    Arblib.mul!(m[1], x, y)
    return Arblib.sub!(t, z, m[1])
end
