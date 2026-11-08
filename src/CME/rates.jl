# The minute-boundary rate-constant update.
#
# `data/model/cme/rate_rules.csv` names, for each CME reaction, the node of
# `data/model/nodes.csv` that gives its rate constant from minute 2 on. `RateRules`
# compiles the nodes reachable from those roots into a flat program, once, and
# `evaluate_rates!` runs it on the counts at a minute boundary. Node semantics are the
# ones `data/model/README.md` specifies: Python's, with integers exact and everything
# else in Float64.

const Num = Union{Int,Float64}

@enum Op::UInt8 CONST COUNT ADD SUB MUL DIV POW NEG ABS ROUND TRUNC FLOOR FLOORDIV MOD MIN MAX SELECT_GT

const OPS = Dict("const" => CONST, "count" => COUNT, "add" => ADD, "sub" => SUB, "mul" => MUL, "div" => DIV,
                 "pow" => POW, "neg" => NEG, "abs" => ABS, "round" => ROUND, "trunc" => TRUNC, "floor" => FLOOR,
                 "floordiv" => FLOORDIV, "mod" => MOD, "min" => MIN, "max" => MAX, "select_gt" => SELECT_GT)

"""
    RateRules(model_dir, species)

The rate rules of `model_dir` (`data/model`), compiled for counts indexed like `species`
(the CME species names, in LM order). Only the nodes reachable from the rate roots are
kept, renumbered in their topological order; each instruction's arguments are slots of
earlier instructions.
"""
struct RateRules
    op::Vector{Op}
    aptr::Vector{Int32}      # arguments of instruction k: arg[aptr[k]:aptr[k+1]-1]
    arg::Vector{Int32}
    lit::Vector{Num}         # CONST: the literal; COUNT: the species index; else unused
    roots::Vector{Int32}     # the slot of each reaction's rate constant
    vals::Vector{Num}        # workspace, one value per instruction: not thread-safe, use one RateRules per task
end

# A `const` literal: an integer unless it has `.`, `e`, `inf` or `nan` (README).
parse_literal(s) = any(t -> occursin(t, s), (".", "e", "inf", "nan")) ? parse(Float64, s) : parse(Int, s)

function RateRules(model_dir::AbstractString, species::AbstractVector{<:AbstractString})
    nodes = Tuple{Op,String}[]
    for (k, line) in enumerate(Iterators.drop(eachline(joinpath(model_dir, "nodes.csv")), 1))
        id, op, args = split(line, ','; limit=3)
        parse(Int, id) == k || error("nodes.csv is not in id order at line $(k + 1)")
        push!(nodes, (OPS[op], args))
    end
    roots = Int[]
    for (k, line) in enumerate(Iterators.drop(eachline(joinpath(model_dir, "cme", "rate_rules.csv")), 1))
        idx, node = split(line, ',')
        parse(Int, idx) == k || error("rate_rules.csv is not in index order at line $(k + 1)")
        push!(roots, parse(Int, node))
    end
    operands(i) = nodes[i][1] in (CONST, COUNT) ? Int[] : parse.(Int, split(nodes[i][2], ';'))

    # Mark the nodes reachable from the roots. Ids are topological (arguments have
    # smaller ids), so one descending sweep reaches everything.
    keep = falses(length(nodes))
    keep[roots] .= true
    for i in length(nodes):-1:1
        keep[i] && (keep[operands(i)] .= true)
    end
    slot = cumsum(keep)
    sidx = Dict(s => k for (k, s) in enumerate(species))

    op, lit, args = Op[], Num[], Vector{Int}[]
    for i in findall(keep)
        o, a = nodes[i]
        push!(op, o)
        push!(lit, o == CONST ? parse_literal(a) : o == COUNT ? sidx[a] : 0)
        push!(args, slot[operands(i)])
    end
    return RateRules(op, Int32.(cumsum([1; length.(args)])), Int32.(reduce(vcat, args; init=Int[])), lit,
                     Int32.(slot[roots]), Vector{Num}(undef, length(op)))
end

nrules(r::RateRules) = length(r.roots)

"""
    evaluate_rates!(rates, rules, counts) -> rates

Fill `rates[j]` with reaction `j`'s rate constant at `counts` (the CME counts at a minute
boundary, indexed like the species `rules` was compiled for). The rules are evaluated
with their Python semantics (integers exact, everything else Float64) whatever the
element type `T` of `rates`; each rate constant is rounded to `T` once, at the end
(the reduced-precision arms; a no-op for Float64).
"""
function evaluate_rates!(rates::AbstractVector{T}, r::RateRules, counts::AbstractVector{<:Integer}) where {T<:AbstractFloat}
    v = r.vals
    @inbounds for k in eachindex(r.op)
        o = r.op[k]
        p, q = r.aptr[k], r.aptr[k+1] - Int32(1)
        v[k] = if o == CONST
            r.lit[k]
        elseif o == COUNT
            Int(counts[r.lit[k]::Int])
        elseif o == MIN || o == MAX
            nary(o, v, r.arg, p, q)
        elseif o == SELECT_GT
            gt(v[r.arg[p]], v[r.arg[p+1]]) ? v[r.arg[p+2]] : v[r.arg[p+3]]
        elseif p == q
            unary(o, v[r.arg[p]])
        else
            binary(o, v[r.arg[p]], v[r.arg[p+1]])
        end
    end
    @inbounds for j in eachindex(rates, r.roots)
        rates[j] = T(Float64(v[r.roots[j]]))
    end
    return rates
end

evaluate_rates(r::RateRules, counts) = evaluate_rates!(Vector{Float64}(undef, nrules(r)), r, counts)

# Python's comparison of int and float is exact, as Julia's is.
gt(a::Num, b::Num) = a > b

# Python's builtin min/max: the first extreme argument, keeping its type.
function nary(o, v, arg, p, q)
    m = v[arg[p]]
    for s in (p+1):q
        x = v[arg[s]]
        if o == MAX ? x > m : x < m
            m = x
        end
    end
    return m
end

function unary(o::Op, a::Num)::Num
    o == NEG && return a isa Int ? Base.checked_neg(a) : -a
    o == ABS && return a isa Int ? Base.checked_abs(a) : abs(a)
    a isa Int && return a                              # round/trunc/floor of an int
    o == ROUND && return round(Int, a)                 # half to even, as Python's round
    o == TRUNC && return trunc(Int, a)
    o == FLOOR && return floor(Int, a)
    error("not a unary op: $o")
end

binary(o::Op, a::Int, b::Int) = int_binary(o, a, b)
binary(o::Op, a::Num, b::Num) = float_binary(o, Float64(a), Float64(b))

# int op int. Python's ints never overflow, so overflow is an error here, not a wrap.
function int_binary(o::Op, a::Int, b::Int)::Num
    o == ADD && return Base.checked_add(a, b)
    o == SUB && return Base.checked_sub(a, b)
    o == MUL && return Base.checked_mul(a, b)
    o == DIV && return int_truediv(a, b)
    o == POW && return b >= 0 ? checked_ipow(a, b) : float_binary(POW, Float64(a), Float64(b))
    o == FLOORDIV && return fld(a, b)                  # Python // and %; both throw on b = 0
    o == MOD && return mod(a, b)
    error("not a binary op: $o")
end

# Python's int / int is correctly rounded; so is Float64 division while both are exact.
function int_truediv(a::Int, b::Int)
    b == 0 && throw(DivideError())
    max(abs(a), abs(b)) <= maxintfloat(Float64) || error("int / int beyond 2^53 is not supported")
    return Float64(a) / Float64(b)
end

function checked_ipow(a::Int, b::Int)
    r = 1
    for _ in 1:b
        r = Base.checked_mul(r, a)
    end
    return r
end

function float_binary(o::Op, a::Float64, b::Float64)::Float64
    o == ADD && return a + b
    o == SUB && return a - b
    o == MUL && return a * b
    o == DIV && return b == 0 ? throw(DivideError()) : a / b
    o == POW && return python_pow(a, b)
    o == FLOORDIV && return python_divmod(a, b)[1]
    o == MOD && return python_divmod(a, b)[2]
    error("not a binary op: $o")
end

# CPython's float ** float calls the C library's pow; so does this, rather than Julia's
# own ^, which can differ from it in the last bit. The library is named: a bare `:pow`
# resolves to glibc's on Julia 1.11 but not on 1.13, where it differs in the last bit.
const LIBM = Sys.islinux() ? "libm.so.6" : "libm"

function python_pow(a::Float64, b::Float64)
    a == 0 && b < 0 && throw(DivideError())
    a < 0 && !isinteger(b) && throw(DomainError((a, b), "negative base to a fractional power"))
    r = ccall((:pow, LIBM), Float64, (Float64, Float64), a, b)
    isfinite(r) || !isfinite(a) || !isfinite(b) || throw(OverflowError("pow($a, $b)"))
    return r
end

# CPython's float_divmod (Objects/floatobject.c): (a // b, a % b) for floats.
function python_divmod(a::Float64, b::Float64)
    b == 0 && throw(DivideError())
    m = rem(a, b)                                      # C fmod
    d = (a - m) / b
    if m != 0
        if (b < 0) != (m < 0)
            m += b
            d -= 1.0
        end
    else
        m = copysign(0.0, b)
    end
    if d != 0
        f = floor(d)
        d - f > 0.5 && (f += 1.0)
    else
        f = copysign(0.0, a / b)
    end
    return f, m
end
