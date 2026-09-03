# Bridge-file reader.
#
# A MANAGE bridge workbook describes its own contents in the `Layout` sheet: one row per GAMS
# symbol with (data type, name, anchor cell, rdim, cdim), following GDXXRW conventions:
#   * `dset` rdim=1 : one column of labels starting at the anchor (a description column may follow)
#   * `set`  rdim=2 : two label columns starting at the anchor
#   * `par`  rdim=r, cdim=c : c header rows starting at the anchor row (headers begin r columns to
#     the right of the anchor), r label columns starting at the anchor column (labels begin c rows
#     below the anchor); values fill the block. rdim=0 or cdim=0 are allowed.
# Labels are lower-cased and stripped because GAMS labels are case-insensitive.

"""
    canon(x) -> String

Canonical (lower-case, stripped) form of a label. Integral numbers become their integer string.
"""
function canon(x)
    x isa Number && isinteger(x) && return string(Int(x))
    return lowercase(strip(string(x)))
end

"""
    numval(x)

Parse a bridge-file cell: `missing` stays missing, numbers become Float64, the GAMS tokens
`eps` → 0.0 and `inf`/`+inf` → Inf; other strings are returned unchanged.
"""
function numval(x)
    x === missing && return missing
    x isa Number && return Float64(x)
    s = lowercase(strip(string(x)))
    isempty(s) && return missing
    s == "eps" && return 0.0
    s in ("inf", "+inf", "infinity", "+infinity") && return Inf
    s in ("-inf", "-infinity") && return -Inf
    v = tryparse(Float64, s)
    return v === nothing ? String(strip(string(x))) : v
end

struct BridgeTable
    rowkeys::Vector{Any}     # String, or Tuple of Strings when rdim > 1 (empty when rdim == 0)
    colkeys::Vector{Any}     # String, or Tuple of Strings when cdim > 1
    vals::Matrix{Any}        # missing, Float64 or String
end

Base.size(t::BridgeTable) = size(t.vals)

"Look up a value by row and column key (missing keys give `missing`)."
function Base.getindex(t::BridgeTable, r, c)
    ri = findfirst(==(r), t.rowkeys); ci = findfirst(==(c), t.colkeys)
    (ri === nothing || ci === nothing) && return missing
    return t.vals[ri, ci]
end

"Numeric lookup with a default for missing cells or keys."
function getnum(t::BridgeTable, r, c, default)
    v = t[r, c]
    return (v === missing || !(v isa Number)) ? default : v
end

struct Bridge
    path::String
    layout::Vector{NamedTuple{(:name, :type, :location, :rdim, :cdim), Tuple{String, String, String, Int, Int}}}
    sets::Dict{String, Vector{String}}
    descr::Dict{String, Dict{String, String}}
    maps::Dict{String, Vector{Tuple{String, String}}}
    pars::Dict{String, BridgeTable}
end

function Base.show(io::IO, b::Bridge)
    print(io, "Bridge(", basename(b.path), ": ", length(b.sets), " sets, ", length(b.maps), " maps, ",
          length(b.pars), " parameter tables)")
end

_sheet(xf, name) = begin
    names = XLSX.sheetnames(xf)
    k = findfirst(n -> lowercase(n) == lowercase(name), names)
    k === nothing ? nothing : xf[names[k]]
end

function _split_anchor(loc::AbstractString)
    parts = split(loc, '!')
    length(parts) == 2 || error("Layout location '$loc' must be of the form Sheet!Cell")
    ref = XLSX.CellRef(String(parts[2]))
    return String(parts[1]), XLSX.row_number(ref), XLSX.column_number(ref)
end

function _read_layout(xf)
    ws = _sheet(xf, "Layout")
    ws === nothing && error("bridge file has no Layout sheet")
    dim = XLSX.get_dimension(ws)
    nrow = XLSX.row_number(dim.stop)
    hdr = findfirst(r -> canon(something(ws[r, 3], "")) == "name", 1:nrow)
    hdr === nothing && error("Layout sheet: header row with 'Name' not found")
    out = NamedTuple{(:name, :type, :location, :rdim, :cdim), Tuple{String, String, String, Int, Int}}[]
    for r in hdr+1:nrow
        name = ws[r, 3]; loc = ws[r, 4]
        (name === missing || loc === missing) && continue
        rd = ws[r, 5]; cd = ws[r, 6]
        typ = canon(something(ws[r, 2], "par"))
        rdim = rd === missing ? 0 : Int(rd); cdim = cd === missing ? 0 : Int(cd)
        # GDXXRW default for a parameter without explicit dimensions is rdim = cdim = 1
        typ == "par" && rd === missing && cd === missing && (rdim = 1; cdim = 1)
        push!(out, (name = canon(name), type = typ, location = String(strip(string(loc))), rdim = rdim, cdim = cdim))
    end
    return out
end

function _read_table(ws, r0::Int, c0::Int, rdim::Int, cdim::Int)
    colkeys = Any[]
    c = c0 + rdim
    if cdim == 0
        push!(colkeys, "value")
    else
        prev = fill("", cdim)
        while true
            hs = [ws[r0 + k, c] for k in 0:cdim-1]
            all(ismissing, hs) && break
            labs = String[]
            for k in 1:cdim
                if hs[k] === missing            # merged/blank upper-level header: carry forward
                    push!(labs, prev[k])
                else
                    push!(labs, canon(hs[k]))
                end
            end
            prev = labs
            push!(colkeys, cdim == 1 ? labs[1] : Tuple(labs))
            c += 1
        end
    end
    rowkeys = Any[]
    r = r0 + cdim
    if rdim == 0
        push!(rowkeys, "value")
    else
        while true
            ls = [ws[r, c0 + k] for k in 0:rdim-1]
            ls[1] === missing && break
            push!(rowkeys, rdim == 1 ? canon(ls[1]) : Tuple(canon.(something.(ls, ""))))
            r += 1
        end
    end
    vals = Matrix{Any}(missing, length(rowkeys), length(colkeys))
    for (i, _) in enumerate(rowkeys), (j, _) in enumerate(colkeys)
        vals[i, j] = numval(ws[r0 + cdim + i - 1, c0 + rdim + j - 1])
    end
    return BridgeTable(rowkeys, colkeys, vals)
end

"""
    read_bridge(path) -> Bridge

Read every symbol listed in the bridge workbook's `Layout` sheet.
"""
function read_bridge(path::AbstractString)
    xf = XLSX.readxlsx(path)
    layout = _read_layout(xf)
    # anchor columns per sheet, used to decide whether a dset has a description column
    anchors = Dict{String, Set{Int}}()
    for e in layout
        sh, _, c0 = _split_anchor(e.location)
        push!(get!(anchors, lowercase(sh), Set{Int}()), c0)
    end
    sets = Dict{String, Vector{String}}(); descr = Dict{String, Dict{String, String}}()
    maps = Dict{String, Vector{Tuple{String, String}}}(); pars = Dict{String, BridgeTable}()
    for e in layout
        sh, r0, c0 = _split_anchor(e.location)
        ws = _sheet(xf, sh)
        if ws === nothing
            @warn "bridge: sheet '$sh' for symbol '$(e.name)' not found; skipped"
            continue
        end
        if e.type == "dset" || (e.type == "set" && e.rdim == 1)
            labs = String[]; ds = Dict{String, String}()
            hasdesc = !((c0 + 1) in anchors[lowercase(sh)])
            r = r0
            while true
                v = ws[r, c0]
                v === missing && break
                l = canon(v); push!(labs, l)
                if hasdesc
                    d = ws[r, c0 + 1]
                    d === missing || (ds[l] = String(strip(string(d))))
                end
                r += 1
            end
            sets[e.name] = labs; descr[e.name] = ds
        elseif e.type == "set"
            pairs = Tuple{String, String}[]
            r = r0
            while true
                v1 = ws[r, c0]; v2 = ws[r, c0 + 1]
                v1 === missing && break
                v2 === missing || push!(pairs, (canon(v1), canon(v2)))
                r += 1
            end
            maps[e.name] = pairs
        else
            pars[e.name] = _read_table(ws, r0, c0, e.rdim, e.cdim)
        end
    end
    return Bridge(String(path), layout, sets, descr, maps, pars)
end

"Scalar from the `defPar` table (or another rdim=1/cdim=0 table) with a default."
function defpar(b::Bridge, name::AbstractString, default)
    t = get(b.pars, "defpar", nothing)
    t === nothing && return default
    v = t[canon(name), "value"]
    return (v === missing || !(v isa Number)) ? default : v
end
