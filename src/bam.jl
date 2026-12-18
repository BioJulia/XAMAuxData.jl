module BAM

import ..AuxTag, ..AbstractAuxiliary, ..Hex
import ..AUX_NUMBER_TYPES, ..AUX_INTEGER_TYPES, ..try_auxtag, ..Error, ..Errors
import ..is_printable, ..load_hex, ..iter_encodings, ..AbstractEncodedIterator
import ..is_printable_char, ..as_bam_aux_value, ..get_type_tag, ..hexencode!, ..AuxException
import ..striptype, ..validate_hex, ..is_well_formed, ..load_encoded, ..setindex_nonexisting!
import ..unalias_value, ..all_encodings, ..check_not_shrunk, ..append_converted!

public Auxiliary, AuxTag, Error, Errors

using MemoryViews: MemoryViews, ImmutableMemoryView, MutableMemoryView, MemoryView
using StringViews: StringView

"""
    BAM.Auxiliary{T <: AbstractVector{UInt8}} <: AbstractDict{AuxTag, Any}

Lazily loaded `AbstractDict` representing the auxiliary data fields of a BAM
record. Immutable aux's can be constructed with `Auxiliary(x)` for any `x`
with `MemoryView(x)` defined.
Mutable aux data is constructed with `Auxiliary(x::Vector{UInt8}, start::Int)`,
where `start` gives the first index of the used data in `x` - all data before
`start` will be ignored and never modified.

# Examples
```jldoctest
julia> immut = BAM.Auxiliary("KJS\7\\0ABZabc\\0");

julia> immut["KJ"]
0x0007

julia> haskey(immut, "AB")
true
```

# Extended help
Since fields of `Auxiliary` are lazily loaded, auxiliaries may contain invalid
data even after successful construction.
`Auxiliary` operates with two distinct notions of invalid data - malformedness
and invalidness. See [`is_well_formed`](@ref) for their definitions.

Values loaded from a mutable `Auxiliary` may be views into its data, and are
invalidated by mutating the `Auxiliary`.
See the section "Values may be views into the auxiliary" in the documentation.

Keys are converted to [`AuxTag`](@ref) by all methods, including lookups such
as `haskey` and `get`. Unlike `Dict`, which returns `false` from `haskey` for a key
of the wrong type, these methods throw if the key cannot be converted to a valid
`AuxTag`. Such a key is a type error by the caller: Use [`try_auxtag`](@ref) to
check keys of unknown validity.
"""
struct Auxiliary{T <: AbstractVector{UInt8}} <: AbstractAuxiliary{T}
    x::T
    start::Int

    function Auxiliary(v::Vector{UInt8}, i::Integer)
        ((i - 1) % UInt) > (length(v) % UInt) && error("Start index must be in 1:length(vector) + 1")
        return new{Vector{UInt8}}(v, Int(i)::Int)
    end

    function Auxiliary(x)
        mem = ImmutableMemoryView(x)
        eltype(mem) == UInt8 || error("Must construct Auxiliary from MemoryView{UInt8}")
        return new{ImmutableMemoryView{UInt8}}(mem, 1)
    end
end

striptype(::Type{<:Auxiliary}) = Auxiliary
Base.empty(::Type{Auxiliary}) = Auxiliary(UInt8[], 1)

const MutableAuxiliary = Auxiliary{Vector{UInt8}}

MemoryViews.MemoryView(x::Auxiliary) = @inbounds MemoryView(x.x)[x.start:end]

function Base.empty!(x::MutableAuxiliary)
    check_not_shrunk(x)
    resize!(x.x, x.start - 1)
    return x
end

Base.isempty(x::Auxiliary) = x.start > length(x.x)

function Base.iterate(aux::Auxiliary, state::Int = 1)
    it = iter_encodings(aux)
    itval = iterate(it, state)
    itval === nothing && return nothing
    (val, new_state) = itval
    val isa Error && throw(AuxException(val))
    (key, typetag, span) = val
    value = load_auxvalue(typetag, @inbounds it.mem[span])
    return (key => value, new_state)
end

struct EncodedIterator <: AbstractEncodedIterator
    mem::ImmutableMemoryView{UInt8}
end

iter_encodings(aux::Auxiliary) = EncodedIterator(ImmutableMemoryView(aux))

function Base.isvalid(aux::Auxiliary; check_duplicates::Bool = true)
    return all_encodings(aux, check_duplicates) do it, (_, eltype, span)
        validate_encoding(eltype, @inbounds it.mem[span])
    end
end

function validate_encoding(type_tag::UInt8, mem::ImmutableMemoryView{UInt8})::Bool
    return if type_tag == UInt8('A')
        length(mem) == 1 || return false
        b = @inbounds mem[1]
        is_printable_char(b)
        # Binary integers, or arrays of binary integers cannot be invalid
    elseif type_tag in (UInt8('c'), UInt8('C'), UInt8('s'), UInt8('S'), UInt8('I'), UInt8('i'))
        true
    elseif type_tag == UInt8('f')
        !(load_auxvalue(type_tag, mem) isa Error)
    elseif type_tag == UInt8('B')
        # Only float arrays can be invalid
        @inbounds(mem[1]) != UInt8('f') || !(load_array(mem) isa Error)
    elseif type_tag == UInt8('H')
        zeropos = findnext(iszero, mem, 1)
        isnothing(zeropos) && return false
        validate_hex(mem[1:(zeropos - 1)])
    elseif type_tag == UInt8('Z')
        zeropos = findnext(iszero, mem, 1)
        isnothing(zeropos) && return false
        is_printable(mem[1:(zeropos - 1)])
    else
        false
    end
end

# Inlined, since on Julia 1.14 this is otherwise not inlined, and its return
# value is then heap allocated on every iteration.
@inline function Base.iterate(it::EncodedIterator, state::Int = 1)
    mem = it.mem
    state > length(mem) && return nothing
    state > length(mem) - 3 && return (Errors.TooShortMemory, length(mem) + 1)
    t1 = @inbounds mem[state]
    t2 = @inbounds mem[state + 1]
    tag = @something try_auxtag(t1, t2) return (Errors.InvalidAuxTag, length(mem) + 1)
    type_tag = @inbounds mem[state + 2]
    start = state + 3
    data_length = length(mem) - start + 1
    # One byte values
    stop = if type_tag in (UInt8('C'), UInt8('c'), UInt8('A'))
        start
        # Two byte values
    elseif type_tag in (UInt8('S'), UInt8('s'))
        data_length < 2 && return (Errors.TooShortMemory, length(mem) + 1)
        start + 1
        # Four byte values
    elseif type_tag in (UInt8('I'), UInt8('i'), UInt8('f'))
        data_length < 4 && return (Errors.TooShortMemory, length(mem) + 1)
        start + 3
        # Null-terminated values
    elseif type_tag in (UInt8('Z'), UInt8('H'))
        zeropos = findnext(iszero, mem, start)
        isnothing(zeropos) && return (Errors.NoNullByte, length(mem) + 1)
        zeropos
        # Arrays
    elseif type_tag == UInt8('B')
        # Minimum data length for empty array:
        # Array element type byte plus 4 for array length
        data_length < 5 && return (Errors.TooShortMemory, length(mem) + 1)
        eltype_tag = @inbounds mem[start]
        # Don't use dispatch here for efficiency to avoid type instability
        eltype_size = if eltype_tag in (UInt8('C'), UInt8('c'))
            1
        elseif eltype_tag in (UInt8('S'), UInt8('s'))
            2
        elseif eltype_tag in (UInt8('I'), UInt8('i'), UInt8('f'))
            4
        else
            return (Errors.InvalidArrayEltype, length(mem) + 1)
        end
        # Note: All BAM integers are little endian so we can do this
        n_elements = @inbounds begin
            mem[start + 1] % UInt32 |
                (mem[start + 2] % UInt32) << 8 |
                (mem[start + 3] % UInt32) << 16 |
                (mem[start + 4] % UInt32) << 24
        end
        len = n_elements * eltype_size
        data_length < len + 5 && return (Errors.TooShortMemory, length(mem) + 1)
        start + 4 + len
    else
        return (Errors.InvalidTypeTag, length(mem) + 1)
    end
    return ((tag, type_tag, start:stop), stop + 1)
end

function load_array(mem::ImmutableMemoryView{UInt8})
    # This might not be possible to hit in practise.
    length(mem) < 5 && return Errors.InvalidArray
    @inbounds begin
        eltype_tag = mem[1]
        n_elements = mem[2] % UInt32 |
            (mem[3] % UInt32) << 8 |
            (mem[4] % UInt32) << 16 |
            (mem[5] % UInt32) << 24
    end
    data = @inbounds mem[6:end]
    # Branch on the tag instead of looking up the element type in a dict,
    # such that the element type is known statically, which is required
    # for compiling with `juliac --trim`.
    return if eltype_tag == UInt8('C')
        load_array(UInt8, n_elements, data)
    elseif eltype_tag == UInt8('c')
        load_array(Int8, n_elements, data)
    elseif eltype_tag == UInt8('S')
        load_array(UInt16, n_elements, data)
    elseif eltype_tag == UInt8('s')
        load_array(Int16, n_elements, data)
    elseif eltype_tag == UInt8('I')
        load_array(UInt32, n_elements, data)
    elseif eltype_tag == UInt8('i')
        load_array(Int32, n_elements, data)
    elseif eltype_tag == UInt8('f')
        load_array(Float32, n_elements, data)
    else
        # Unreachable: This byte has already been validated in the EncodedIterator
        Errors.InvalidArray
    end
end

function load_array(::Type{T}, n_elements::UInt32, mem::ImmutableMemoryView{UInt8}) where {T}
    res = reinterpret(T, mem)
    # Should not be possible, since the number of elements is used to determine
    # the memory size
    length(res) == n_elements || return Errors.InvalidArray
    # NaN and Inf are not permitted by the SAM specs
    T === Float32 && !all(isfinite, res) && return Errors.InvalidArray
    return res
end

function load_auxvalue(type_tag::UInt8, mem::ImmutableMemoryView{UInt8})
    return if type_tag == UInt8('C')
        @inbounds mem[1]
    elseif type_tag == UInt8('c')
        @inbounds mem[1] % Int8
    elseif type_tag == UInt8('A')
        c = @inbounds mem[1]
        is_printable_char(c) || return Errors.InvalidChar
        Char(c)
    else
        GC.@preserve mem begin
            ptr = pointer(mem)
            if type_tag == UInt8('s')
                ltoh(unsafe_load(Ptr{Int16}(ptr)))
            elseif type_tag == UInt8('S')
                ltoh(unsafe_load(Ptr{UInt16}(ptr)))
            elseif type_tag == UInt8('i')
                ltoh(unsafe_load(Ptr{Int32}(ptr)))
            elseif type_tag == UInt8('I')
                ltoh(unsafe_load(Ptr{UInt32}(ptr)))
            elseif type_tag == UInt8('f')
                f = ltoh(unsafe_load(Ptr{Float32}(ptr)))
                # NaN and Inf are not permitted by the SAM specs
                isfinite(f) ? f : Errors.InvalidFloat
            elseif type_tag == UInt8('Z')
                # Compensate for null terminator byte
                sm = @inbounds mem[1:(end - 1)]
                is_printable(sm) ? StringView(sm) : Errors.InvalidString
            elseif type_tag == UInt8('H')
                mem = @inbounds mem[1:(end - 1)]
                load_hex(mem)
            elseif type_tag == UInt8('B')
                load_array(mem)
            else
                # should be unreachable, has been validated in EncodedIterator
                Errors.InvalidTypeTag
            end
        end
    end
end

function Base.delete!(aux::MutableAuxiliary, k)
    check_not_shrunk(aux)
    key = convert(AuxTag, k)
    for v in iter_encodings(aux)
        v isa Error && throw(AuxException(v))
        (tag, _, span) = v
        if tag == key
            offset = aux.start - 1
            deleteat!(aux.x, (first(span) - 3 + offset):(last(span) + offset))
            break
        end
    end
    return aux
end

bytes_needed(x::Union{Int8, UInt8, Char}) = 1
bytes_needed(x::Union{Int16, UInt16}) = 2
bytes_needed(x::Union{Int32, UInt32, Float32}) = 4

bytes_needed(x::AbstractString) = length(MemoryView(codeunits(x))) + 1 # null byte
bytes_needed(x::Hex) = 2 * length(x.x) + 1 # null byte

function bytes_needed(x::AbstractVector{<:AUX_NUMBER_TYPES})
    base = 1 + 4
    return isempty(x) ? base : base + bytes_needed(@inbounds x[1]) * length(x)
end

as_bam_aux_value(x::AUX_INTEGER_TYPES) = x

# We do not choose an integer type on behalf of the user, since the
# type is part of the BAM encoding.
function as_bam_aux_value(::Integer)
    throw(
        ArgumentError(
            "BAM integers must be of type Int8, UInt8, Int16, UInt16, Int32 or UInt32",
        ),
    )
end

function Base.setindex!(aux::MutableAuxiliary, val, k)
    check_not_shrunk(aux)
    key = convert(AuxTag, k)
    for v in iter_encodings(aux)
        v isa Error && throw(AuxException(v))
        (tag, type_tag, span) = v
        if tag == key
            bam_val = unalias_value(aux.x, as_bam_aux_value(val))
            n_bytes_needed = bytes_needed(bam_val)
            if length(span) > n_bytes_needed
                leftshift = length(span) - n_bytes_needed
                offset = aux.start - 1
                deleteat!(aux.x, (first(span) - 1 + offset):(first(span) - 2 + leftshift + offset))
                # Shift right
            elseif length(span) < n_bytes_needed
                rightshift = n_bytes_needed - length(span)
                oldsize = length(aux.x)
                resize!(aux.x, oldsize + rightshift)
                mem = MemoryView(aux)
                @inbounds for i in length(mem):-1:(last(span) + rightshift + 1)
                    mem[i] = mem[i - rightshift]
                end
            end
            mem = @inbounds MemoryView(aux)[(first(span) - 1):(first(span) + n_bytes_needed - 1)]
            write_auxvalue_typetag!(mem, bam_val)
            return aux
        end
    end
    setindex_nonexisting!(aux, val, key)
    return aux
end

function setindex_nonexisting!(aux::MutableAuxiliary, val, k)
    check_not_shrunk(aux)
    key = convert(AuxTag, k)
    return append_converted!(aux, unalias_value(aux.x, as_bam_aux_value(val)), key)
end

# `bam_val` must already have been converted with `as_bam_aux_value`
function append_converted!(aux::MutableAuxiliary, bam_val, key::AuxTag)
    n_bytes_needed = bytes_needed(bam_val)
    data = aux.x
    old_len = length(data)
    resize!(data, old_len + 3 + n_bytes_needed)
    @inbounds data[old_len + 1] = key.x[1]
    @inbounds data[old_len + 2] = key.x[2]
    mem = @inbounds MemoryView(aux)[(end - n_bytes_needed):end]
    write_auxvalue_typetag!(mem, bam_val)
    return aux
end

function write_auxvalue_typetag!(mem::MutableMemoryView{UInt8}, bam_val)
    type_tag = get_type_tag(typeof(bam_val))
    @inbounds mem[1] = type_tag
    return if type_tag in (UInt8('C'), UInt8('c'))
        @inbounds mem[2] = reinterpret(UInt8, bam_val)
    elseif type_tag == UInt8('A')
        @inbounds mem[2] = (reinterpret(UInt32, bam_val) >> 24) % UInt8
    else
        GC.@preserve mem begin
            ptr = pointer(mem) + 1
            if type_tag in (UInt8('S'), UInt8('s'))
                unsafe_store!(Ptr{UInt16}(ptr), htol(reinterpret(UInt16, bam_val)))
            elseif type_tag in (UInt8('i'), UInt8('I'), UInt8('f'))
                unsafe_store!(Ptr{UInt32}(ptr), htol(reinterpret(UInt32, bam_val)))
            elseif type_tag == UInt8('Z')
                unsafe_copyto!(mem[2:end], ImmutableMemoryView(codeunits(bam_val)))
                @inbounds mem[end] = 0x00
            elseif type_tag == UInt8('H')
                m = @inbounds mem[2:(end - 1)]
                hexencode!(m, bam_val)
                @inbounds mem[end] = 0x00
            elseif type_tag == UInt8('B')
                eltype_tag = get_type_tag(eltype(bam_val))
                @inbounds mem[2] = eltype_tag
                unsafe_store!(Ptr{UInt32}(ptr) + 1, htol(length(bam_val) % UInt32))
                ptr = Ptr{eltype(bam_val)}(ptr + 5)
                for num in bam_val
                    unsafe_store!(ptr, htol(num))
                    ptr += sizeof(num)
                end
            else
                error("Unreachable")
            end
        end
    end
end

function load_encoded(aux::Auxiliary, (_, typetag, span)::Tuple{AuxTag, UInt8, UnitRange{Int}})
    return load_auxvalue(typetag, @inbounds ImmutableMemoryView(aux)[span])
end

end # module
