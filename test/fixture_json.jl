# A minimal JSON reader for the test fixtures, so the tests need no JSON package.
#
# Objects become Dict{String,Any}, arrays Vector{Any}, integer literals Int and other
# numbers Float64 (parsed correctly rounded, as any conforming reader does). The fixtures
# hold only objects, arrays, numbers and escape-free strings; a string escape is an error.

function parsefile_json(path::AbstractString)
    s = read(path)
    v, i = json_value(s, json_skip(s, 1))
    json_skip(s, i) > length(s) || error("$path: trailing data at byte $i")
    return v
end

json_skip(s, i) = (while i <= length(s) && s[i] in (UInt8(' '), UInt8('\t'), UInt8('\n'), UInt8('\r')); i += 1; end; i)

function json_value(s, i)
    c = s[i]
    if c == UInt8('{')
        d = Dict{String,Any}()
        i = json_skip(s, i + 1)
        s[i] == UInt8('}') && return d, i + 1
        while true
            k, i = json_string(s, i)
            i = json_skip(s, i)
            s[i] == UInt8(':') || error("expected ':' at byte $i")
            d[k], i = json_value(s, json_skip(s, i + 1))
            i = json_skip(s, i)
            s[i] == UInt8('}') && return d, i + 1
            s[i] == UInt8(',') || error("expected ',' or '}' at byte $i")
            i = json_skip(s, i + 1)
        end
    elseif c == UInt8('[')
        a = Any[]
        i = json_skip(s, i + 1)
        s[i] == UInt8(']') && return a, i + 1
        while true
            v, i = json_value(s, i)
            push!(a, v)
            i = json_skip(s, i)
            s[i] == UInt8(']') && return a, i + 1
            s[i] == UInt8(',') || error("expected ',' or ']' at byte $i")
            i = json_skip(s, i + 1)
        end
    elseif c == UInt8('"')
        return json_string(s, i)
    else
        j = i
        while j <= length(s) && s[j] in b"+-.0123456789eE"
            j += 1
        end
        j > i || error("unexpected byte '$(Char(c))' at $i")
        t = String(s[i:j-1])
        return (any(in(b".eE"), s[i:j-1]) ? parse(Float64, t) : parse(Int, t)), j
    end
end

function json_string(s, i)
    s[i] == UInt8('"') || error("expected a string at byte $i")
    j = findnext(==(UInt8('"')), s, i + 1)
    k = findnext(==(UInt8('\\')), s, i + 1)
    k === nothing || k > j || error("string escapes are not supported (byte $k)")
    return String(s[i+1:j-1]), j + 1
end
