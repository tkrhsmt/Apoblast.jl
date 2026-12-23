module Core

using SymPy
using PyCall
using ..Utils
using ..Param

export apply_trans, coeff_matrix, trans_matrix, infinitesimal_trans_matrix, collect_follower

function _is_derivative(expr::Sym)
    return expr.is_Derivative
end

function _is_plain_function_application(model::Model, expr::Sym)
    Bool(expr.is_Atom) && return false
    _is_derivative(expr) && return false
    any(field -> isequal(↓(expr), ↓(field)), model.fields) && return false
    return true
end

function _coord_index_map(model::Model)
    return Dict(coord => i for (i, coord) in pairs(model.coords))
end

function _contains_derivative(expr::Sym)
    return ↓(expr).has(↓(sympy).Derivative)
end

function _field_dummy_maps(model::Model, trans::Transformation)
    field_to_dummy = Dict{Sym,Sym}()
    dummy_to_field = Dict{Sym,Sym}()
    for (i, field) in pairs(model.fields)
        dummy = Sym("__apoblast_field_$i")
        field_to_dummy[field] = dummy
        dummy_to_field[dummy] = trans.fields_replace[i]
    end
    return field_to_dummy, dummy_to_field
end

function _apply_trans_fast(model::Model, trans::Transformation, term::Sym, field_to_dummy::AbstractDict, dummy_to_field::AbstractDict)
    expr = isempty(model.fields) ? term : term.xreplace(field_to_dummy)
    expr = expr.xreplace(trans.coords_replace_dict)
    return isempty(model.fields) ? expr : expr.xreplace(dummy_to_field)
end

function _apply_derivative_rule(model::Model, trans::Transformation, expr::Sym, cache::AbstractDict, coord_index_map::AbstractDict)
    differentiated = _apply_trans_cached(model, trans, expr.args[1], cache, coord_index_map)

    result = differentiated
    for variable_count in expr.args[2:end]
        coord = variable_count.args[1]
        count = Int(variable_count.args[2])
        coord_index = get(coord_index_map, coord, nothing)
        coord_index === nothing && return expr

        for _ in 1:count
            result = sum(
                trans.jacobian_inverse[j, coord_index] * diff(result, model.coords[j]) for
                j in eachindex(model.coords)
            )
        end
    end

    return result
end

function _apply_trans_cached(model::Model, trans::Transformation, term::Sym, cache::AbstractDict, coord_index_map::AbstractDict)
    # Use SymPy's structural equality for lookups. Sym equality can invoke a symbolic proof.
    return get!(cache, ↓(term)) do

        if _is_plain_function_application(model, term)
            transformed_args = map(arg -> _apply_trans_cached(model, trans, arg, cache, coord_index_map), term.args)
            return term.func(transformed_args...)
        end

        _is_derivative(term) && return _apply_derivative_rule(model, trans, term, cache, coord_index_map)

        replacement = get(trans.coords_replace_dict, term, nothing)
        replacement !== nothing && return replacement

        replacement = get(trans.fields_replace_dict, term, nothing)
        replacement !== nothing && return replacement

        return term
    end
end

"""
    apply_trans(model::Model, trans::Transformation, term::Sym)

Applies the given transformation to the specified term (symbolic expression) based on the rules defined in the Transformation struct. The function handles different cases for plain function applications, coordinate replacements, field replacements, and derivatives, recursively applying the transformation as needed.

# Parameters
- `model`: An instance of the Model struct containing defined coordinates and fields.
- `trans`: An instance of the Transformation struct containing the transformation rules.
- `term`: A symbolic expression (Sym) to which the transformation will be applied.
"""
function apply_trans(model::Model, trans::Transformation, term::Sym)
    if !_contains_derivative(term)
        field_to_dummy, dummy_to_field = _field_dummy_maps(model, trans)
        return _apply_trans_fast(model, trans, term, field_to_dummy, dummy_to_field)
    end

    cache = Dict{PyObject,Sym}()
    return _apply_trans_cached(model, trans, term, cache, _coord_index_map(model))
end

# ==============================================================================

function _classify(term::Sym)

    # expand the term to get a sum of products form
    term_ex = expand(term)
    # Match monomials structurally, just as in the transformation cache.
    return pycall(↓(term_ex)."as_coefficients_dict", Dict{PyObject,Sym})
end

function _ordered_free_symbols(terms::Vector{<:Sym})
    symbols = Sym[]
    seen = Set{Sym}()
    for term in terms
        for sym in sort!(collect(free_symbols(term)); by=string)
            if !(sym in seen)
                push!(symbols, sym)
                push!(seen, sym)
            end
        end
    end
    return symbols
end

function _poly_monomial(term::Sym, vars::Vector{Sym})
    poly = sympy.Poly(term, vars..., domain="EX")
    terms = poly.as_dict()
    length(terms) == 1 || return nothing

    exponent, coeff = first(terms)
    coeff == Sym(1) || return nothing
    return Tuple(map(Int, exponent))
end

function _poly_term_from_exponent(vars::Vector{Sym}, exponent)
    term = Sym(1)
    for (var, power) in zip(vars, exponent)
        power == 0 || (term *= var^power)
    end
    return term
end

function _poly_basis_descriptor(terms_before::Vector{<:Sym})
    any(_contains_derivative, terms_before) && return nothing
    vars = _ordered_free_symbols(collect(terms_before))
    isempty(vars) && return nothing
    is_poly(term) = string(term.is_polynomial(vars...)) == "True"
    all(is_poly, terms_before) || return nothing

    basis_map = Dict{Tuple{Vararg{Int}},Int}()
    for (j, term) in pairs(terms_before)
        exponent = _poly_monomial(term, vars)
        exponent === nothing && return nothing
        basis_map[exponent] = j
    end

    return (vars, basis_map)
end

function _poly_coeff_matrix(terms_after::Vector{<:Sym}, terms_before::Vector{<:Sym}, descriptor)
    descriptor === nothing && return nothing
    vars, basis_map = descriptor
    is_poly(term) = string(term.is_polynomial(vars...)) == "True"
    if !all(is_poly, terms_after)
        return nothing
    end
    if any(sym -> !(sym in Set(vars)), Iterators.flatten(free_symbols(term) for term in terms_after))
        return nothing
    end

    row_terms = Vector{Dict{Tuple{Vararg{Int}},Sym}}(undef, length(terms_after))
    leak_exponents = Tuple{Vararg{Int}}[]
    leak_seen = Set{Tuple{Vararg{Int}}}()

    for (i, term) in pairs(terms_after)
        poly_terms = Dict{Tuple{Vararg{Int}},Sym}()
        for (exp, coeff) in sympy.Poly(term, vars..., domain="EX").as_dict()
            exponent = Tuple(map(Int, exp))
            poly_terms[exponent] = coeff
            if !haskey(basis_map, exponent) && !(exponent in leak_seen)
                push!(leak_exponents, exponent)
                push!(leak_seen, exponent)
            end
        end
        row_terms[i] = poly_terms
    end

    T = zeros(Sym, length(terms_after), length(terms_before))
    for (i, poly_terms) in pairs(row_terms)
        for (exponent, coeff) in poly_terms
            j = get(basis_map, exponent, 0)
            j == 0 || (T[i, j] = coeff)
        end
    end

    g = [_poly_term_from_exponent(vars, exponent) for exponent in leak_exponents]
    D = zeros(Sym, length(terms_after), length(g))
    for (j, exponent) in pairs(leak_exponents)
        for (i, poly_terms) in pairs(row_terms)
            D[i, j] = get(poly_terms, exponent, Sym(0))
        end
    end

    return T, D, g
end

function _poly_coeff_matrix(terms_after::Vector{<:Sym}, terms_before::Vector{<:Sym})
    return _poly_coeff_matrix(terms_after, terms_before, _poly_basis_descriptor(terms_before))
end

"""
    coeff_matrix(terms_after::Vector{<:Sym}, terms_before::Vector{<:Sym})

Given two lists of symbolic expressions, `terms_after` and `terms_before`, this function computes the transformation matrix `T` that relates the two sets of terms, as well as a coefficient matrix `D` for any "leak" terms that appear in `terms_after` but not in `terms_before`. The function returns the transformation matrix `T`, the coefficient matrix `D`, and a list of leak terms `g`.

# Parameters
- `terms_after`: A vector of symbolic expressions representing the terms after transformation.
- `terms_before`: A vector of symbolic expressions representing the terms before transformation.
"""
function coeff_matrix(terms_after::Vector{<:Sym}, terms_before::Vector{<:Sym})
    poly_result = _poly_coeff_matrix(terms_after, terms_before)
    poly_result === nothing || return poly_result

    # Get the number of terms (should be the same for both after and before)
    terms_len_after, terms_len_before = length(terms_after), length(terms_before)

    # Classify the terms after transformation to get their coefficients in terms of the original terms
    z = [_classify(term) for term in terms_after]

    # Collect the unique terms from the original terms that appear in the classified terms
    z0 = Sym(0)
    g = Sym[]
    terms_before_set = Set(↓(t) for t in terms_before)
    g_set = Set{PyObject}()
    for term_dict in z
        for (key, coeff) in term_dict
            isequal(↓(coeff), ↓(z0)) && continue
            if !(key in terms_before_set) && !(key in g_set)
                push!(g, Sym(key))
                push!(g_set, key)
            end
        end
    end
    g_len = length(g)

    # Construct the transformation matrix T
    T = zeros(Sym, terms_len_after, terms_len_before)
    for j in 1:terms_len_before
        for i in 1:terms_len_after
            T[i, j] = get(z[i], ↓(terms_before[j]), z0)
        end
    end

    # Construct the coefficient matrix D for the leak terms g
    D = zeros(Sym, terms_len_after, g_len)
    for j in 1:g_len
        for i in 1:terms_len_after
            D[i, j] = get(z[i], ↓(g[j]), z0)
        end
    end

    return T, D, g
end

# ==============================================================================
"""
    trans_matrix(model::Model, trans::Transformation, terms_before::Vector{<:Sym})

Applies the given transformation to a list of symbolic expressions (terms) and computes the transformation matrix `T`, the coefficient matrix `D` for any leak terms, and the list of leak terms `g`. The function first applies the transformation to each term in `terms_before` to get `terms_after`, and then uses the `coeff_matrix` function to compute the matrices and leak terms.

# Parameters
- `model`: An instance of the Model struct containing defined coordinates and fields.
- `trans`: An instance of the Transformation struct containing the transformation rules.
- `terms_before`: A vector of symbolic expressions representing the terms before transformation.
"""
function trans_matrix(model::Model, trans::Transformation, terms_before::Vector{<:Sym}, poly_descriptor=nothing)

    # Apply the transformation to each term in terms_before to get terms_after
    if all(term -> !_contains_derivative(term), terms_before)
        field_to_dummy, dummy_to_field = _field_dummy_maps(model, trans)
        terms_after = [_apply_trans_fast(model, trans, term, field_to_dummy, dummy_to_field) for term in terms_before]
        poly_result = _poly_coeff_matrix(terms_after, terms_before, poly_descriptor)
        poly_result === nothing || return poly_result
    else
        cache = Dict{PyObject,Sym}()
        coord_index_map = _coord_index_map(model)
        terms_after = [_apply_trans_cached(model, trans, term, cache, coord_index_map) for term in terms_before]
    end

    # Compute the transformation matrix T, the coefficient matrix D for the leak terms, and the list of leak terms g
    T, D, g = coeff_matrix(terms_after, terms_before)

    return T, D, g
end

# ==============================================================================
"""
    infinitesimal_trans_matrix(model::Model, trans::Transformation, parameter::Sym, terms_before::Vector{<:Sym})

Applies the transformation to each term, differentiates with respect to the specified parameter, and evaluates at the fixed parameter values. Returns the transformation matrix `T`, the coefficient matrix `D` for leak terms, and the leak terms `g`. Only terms that appear to extend beyond the basis need further simplification.

# Parameters
- `model`: An instance of the Model struct containing defined coordinates and fields.
- `trans`: An instance of the Transformation struct containing the transformation rules.
- `parameter`: A symbolic variable representing the parameter with respect to which the differentiation will be performed.
- `terms_before`: A vector of symbolic expressions representing the terms before transformation.
"""
function infinitesimal_trans_matrix(model::Model, trans::Transformation, parameter::Sym, terms_before::Vector{<:Sym})

    cache = Dict{PyObject,Sym}()
    coord_index_map = _coord_index_map(model)
    terms_after = Sym[]
    sizehint!(terms_after, length(terms_before))
    for term in terms_before
        transformed = _apply_trans_cached(model, trans, term, cache, coord_index_map)
        differentiated = diff(transformed, parameter)
        push!(terms_after, differentiated(trans.parameter_fixed))
    end

    T, D, g = coeff_matrix(terms_after, terms_before)

    # Expansion already resolves polynomial combinations of fields and derivatives.
    # Simplify only if identities could bring excluded terms back into the basis.
    if !isempty(g)
        z = ↓(Sym(0))
        for i in eachindex(terms_after)
            any(j -> !isequal(↓(D[i, j]), z), axes(D, 2)) || continue
            terms_after[i] = simplify(terms_after[i])
        end
        return coeff_matrix(terms_after, terms_before)
    end
    return T, D, g
end

# ==============================================================================

function make_K_matrix!(K, T, X, D)
    K_row_count = 1

    X_row, X_col = size(X)
    T_row, T_col = size(T)
    D_row, D_col = size(D)

    # R T - X R = 0 -> K Rv = 0
    # R : unknown coefficient matrix, Rv : vectorized form of R
    for a in 1:X_row
        for b in 1:T_col

            # R T -> K Rv
            for c in 1:T_row
                K[K_row_count, c+(a-1)*T_col] = T[c, b]
            end

            # - X R -> K Rv
            for d in 1:X_col
                K[K_row_count, b+(d-1)*T_col] -= X[a, d]
            end

            K_row_count += 1
        end
    end

    # R D = 0 -> K Rv = 0
    for a in 1:X_row
        for b in 1:D_col

            # R D -> K Rv
            for c in 1:D_row
                K[K_row_count, c+(a-1)*D_row] = D[c, b]
            end

            K_row_count += 1
        end
    end

    return nothing
end

function sympy_eye(n::Int)

    tmp = zeros(Sym, n, n)
    for i in 1:n
        tmp[i, i] = Sym(1)
    end
    return tmp
end

function _constraint_matrix(K)
    # Transfer only nonzero entries to SymPy, using zero-based indices.
    z = ↓(Sym(0))
    entries = Dict{Tuple{Int,Int},PyObject}()
    for j in axes(K, 2), i in axes(K, 1)
        value = ↓(K[i, j])
        isequal(value, z) || (entries[(i - 1, j - 1)] = value)
    end
    return ↓(sympy).Matrix.from_dok(size(K)..., entries)
end

function _nullspace(projected::PyObject)
    # DomainMatrix solves rational systems exactly and returns basis vectors as rows.
    dm = projected.to_DM()
    if dm.domain.is_ZZ || dm.domain.is_QQ
        return dm.to_field().nullspace(divide_last=true).transpose().to_Matrix()
    end
    vectors = projected.nullspace(simplify=false)
    return isempty(vectors) ? ↓(sympy).zeros(projected.cols, 0) : ↓(sympy).Matrix.hstack(vectors...)
end

function _apply_constraint!(Kb::Union{Nothing,PyObject}, L, L⁺, Li, f̃, f, model::Model, comp_trans::Transformation, trans_builder, span_error::AbstractString, print_progress::Bool)
    T̃, D̃, _ = trans_builder(model, comp_trans, f̃)
    X = L * T̃ * L⁺
    @assert all(iszero, L * D̃) span_error
    Utils.safe_print(print_progress, "  constraint matrix size: $(size(X))")

    T, D, g = trans_builder(model, comp_trans, f)
    print_progress && println("  leak terms: ", g)

    K_row = length(Li) * (length(f) + length(g))
    K_col = length(Li) * length(f)
    K = zeros(Sym, K_row, K_col)
    make_K_matrix!(K, T, X, D)
    Utils.safe_print(print_progress, "  constraint matrix size: $(size(K))")

    # Keep the basis in SymPy across stages to avoid scalar calls for each product.
    mat = _constraint_matrix(K)
    projected = isnothing(Kb) ? mat : mat * Kb
    N = _nullspace(projected)
    Utils.safe_print(print_progress, "  nullity of constraint matrix: $(N.cols)")

    return isnothing(Kb) ? N : Kb * N
end

function coeff_basis(model::Model, library::Library, trans::Tuple{Vararg{Transformation}}, Li::Vector{<:Sym}, f̃::Vector{<:Sym}, print_progress::Bool)

    L, _, gd = coeff_matrix(Li, f̃)
    @assert gd == Sym[] "Li must not include any leak terms that are not in f̃"
    L⁺ = L.pinv()
    f = [library.term...]
    finite_descriptor_f̃ = _poly_basis_descriptor(f̃)
    finite_descriptor_f = _poly_basis_descriptor(f)
    finite_builder = function (model, trans, terms)
        descriptor = terms === f̃ ? finite_descriptor_f̃ : terms === f ? finite_descriptor_f : nothing
        return trans_matrix(model, trans, terms, descriptor)
    end

    Kb = nothing
    Utils.safe_print(print_progress, "kernel dim : $(length(Li) * length(f))")
    Utils.safe_print(print_progress, "library dim: $(length(f))")

    trans_counter = 1
    trans_num = length(trans)
    for comp_trans in trans

        print_progress && println("stage $trans_counter / $trans_num : ", comp_trans)

        if comp_trans.parameter == ()
            Kb = _apply_constraint!(Kb, L, L⁺, Li, f̃, f, model, comp_trans, finite_builder, "Transformed Li must stay within span(f̃)", print_progress)
        else
            for parameter in comp_trans.parameter
                builder = (model, trans, terms) -> infinitesimal_trans_matrix(model, trans, parameter, terms)
                Kb = _apply_constraint!(Kb, L, L⁺, Li, f̃, f, model, comp_trans, builder, "Infinitesimal action on Li must stay within span(f̃)", print_progress)
            end
        end

        trans_counter += 1
    end

    return isnothing(Kb) ? sympy_eye(length(Li) * length(f)) : ↑(Kb)
end

"""
    collect_follower(model::Model, library::Library, Li::Vector{<:Sym}, f̃::Vector{<:Sym}, trans::Transformation...)

Given a model, a library of terms, a set of linearly independent terms `Li`, a set of transformed terms `f̃`, and a variable number of transformations, this function collects the follower terms by applying the transformations to the basis of coefficients obtained from the `coeff_basis` function. The resulting follower terms are returned as a vector.

# Parameters
- `model`: An instance of the Model struct containing defined coordinates and fields.
- `library`: An instance of the Library struct containing the terms to be used in the transformations.
- `Li`: A vector of symbolic expressions representing the linearly independent terms before transformation.
- `f̃`: A vector of symbolic expressions representing the transformed terms after applying the transformations.
- `trans`: A variable number of Transformation instances representing the transformations to be applied.
- `print_progress`: A boolean indicating whether to print progress information.
"""
function collect_follower(model::Model, library::Library, Li::Vector{<:Sym}, f̃::Vector{<:Sym}, trans::Transformation...; print_progress::Bool=true)
    Kb = coeff_basis(model, library, trans, Li, f̃, print_progress)
    Kb_row, Kb_col = size(Kb)

    output = Vector{Vector{Sym}}(undef, Kb_col)
    f = collect(library.term)
    f_length = length(f)
    block_count = Kb_row ÷ f_length
    z = ↓(Sym(0))
    for i in 1:Kb_col
        v = Kb[:, i]
        follower = Vector{Sym}(undef, block_count)
        for block in 1:block_count
            expr = Sym(0)
            offset = (block - 1) * f_length
            for j in 1:f_length
                isequal(↓(v[offset + j]), z) && continue
                expr += v[offset + j] * f[j]
            end
            follower[block] = expr
        end
        output[i] = follower
    end
    return output
end

end
