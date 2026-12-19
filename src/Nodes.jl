"""
    SpeedyCell.Nodes

Internal helpers for evaluating the exported model's expression DAG (`data/model/nodes.csv`)
with the reference Python semantics (integers exact, everything else `Float64`, and
`float ** float` via the C math library's `pow`). Shared by `CME`, `ODE` and `Cell`.
"""
module Nodes

const Num = Union{Int,Float64}

@enum Op::UInt8 CONST COUNT ADD SUB MUL DIV POW NEG ABS ROUND TRUNC FLOOR FLOORDIV MOD MIN MAX SELECT_GT

const OPS = Dict(
    "const" => CONST, "count" => COUNT, "add" => ADD, "sub" => SUB, "mul" => MUL, "div" => DIV,
    "pow" => POW, "neg" => NEG, "abs" => ABS, "round" => ROUND, "trunc" => TRUNC, "floor" => FLOOR,
    "floordiv" => FLOORDIV, "mod" => MOD, "min" => MIN, "max" => MAX, "select_gt" => SELECT_GT,
)

# A `const` literal: an integer unless it has `.`, `e`, `inf` or `nan` (data/model/README.md).
function parse_literal(s::AbstractString)::Num
    ls = lowercase(s)
    any(t -> occursin(t, ls), (".", "e", "inf", "nan")) ? parse(Float64, s) : parse(Int, s)
end

# CPython's float ** float calls the C library's pow; so does this, rather than Julia's
# own ^, which can differ from glibc's in the last bit. The library is named: a bare
# `:pow` resolves to glibc's on Julia 1.11 but not on 1.13.
const LIBM = Sys.islinux() ? "libm.so.6" : "libm"

c_pow(a::Float64, b::Float64) = ccall((:pow, LIBM), Float64, (Float64, Float64), a, b)

# Python's comparison of int and float is exact, as Julia's is.
gt(a::Num, b::Num) = a > b

# Python's builtin min/max: the first extreme argument, keeping its type.
function nary(o::Op, v, arg, p, q)::Num
    m = v[arg[p]]
    for s in (p + 1):q
        x = v[arg[s]]
        if o == MAX ? x > m : x < m
            m = x
        end
    end
    return m
end
nary(o::Op, v, arg) = nary(o, v, arg, firstindex(arg), lastindex(arg))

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

function python_pow(a::Float64, b::Float64)
    a == 0 && b < 0 && throw(DivideError())
    a < 0 && !isinteger(b) && throw(DomainError((a, b), "negative base to a fractional power"))
    r = c_pow(a, b)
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

end # module
