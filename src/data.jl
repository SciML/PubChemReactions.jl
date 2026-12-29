"""
    pubchem_get(url; delays = ExponentialBackOff(; n = 6, first_delay = 2.0, max_delay = 60.0), kwargs...)

Perform a GET request to PubChem/Rhea that survives transient failures.

HTTP.jl's built-in retries back off for at most a few hundred milliseconds, which is
far shorter than PubChem's throttling window (it answers `503` while overloaded), and
by default a stalled connection is never timed out. Requests therefore carry
connect/read-idle timeouts and are retried with a multi-second exponential backoff on
any failure except a definitive `4xx` response (`408`/`429` and — since NCBI can also
transiently answer `404` for records that exist — `404` are retried within the same
bounded budget, after which the error is rethrown so genuinely missing records still
error).

`protocol = :h1` avoids HTTP.jl's HTTP/2 client, whose receive flow-control
accounting is buggy at this package's compat floor: HTTP 2.3.1 (and through
at least 2.6.7) never returns connection-level window credit for response
bytes that arrive but are never read — the refund is present by 2.7.1 — so
one throttle-induced mid-body failure permanently stalls every later request
on the pooled connection (JuliaWeb/HTTP.jl#1371). These calls are sequential
REST GETs, where HTTP/2 multiplexing gains nothing anyway.
"""
function pubchem_get(url; delays = ExponentialBackOff(; n = 6, first_delay = 2.0, max_delay = 60.0), kwargs...)
    get_once = () -> HTTP.request("GET", url; connect_timeout = 30, read_idle_timeout = 120, protocol = :h1, kwargs...)
    return retry(get_once; delays, check = (_, e) -> is_transient_http_failure(e))()
end

function is_transient_http_failure(e)
    e isa HTTP.StatusError || return true
    # NCBI's PUG endpoints can answer 404 for records that exist (issue #93: the
    # downgrade lane got a 404 for CID 5461108, `Atp(4-)`, on the first compound
    # fetch while the same commit's CI lane fetched it fine), so 404 is retried
    # within the bounded budget rather than treated as definitive. A genuinely
    # missing record still errors once the budget is exhausted.
    return e.status >= 500 || e.status in (404, 408, 429)
end

pug_url_name(cname) = joinpath(PUG_URL, "compound/name/$(cname)/record/JSON")
pug_view_url_name(cname) = joinpath(PUG_VIEW_URL, "compound/name/$(cname)/JSON")

pug_url_cid(cid) = joinpath(PUG_URL, "compound/cid/$(cid)/record/JSON")
pug_view_url_cid(cid) = joinpath(PUG_VIEW_URL, "compound/cid/$(cid)/JSON")

# houses all the data and getters
function get_cids_from_cname(cname::AbstractString; verbose = false)
    cname = HTTP.escapeuri(cname)
    input_url = "$(PUG_URL)/compound/name/$(cname)/cids/JSON"
    verbose && @info input_url
    res = pubchem_get(input_url)
    if res.status == 200
        return JSON3.read(String(res.body))::JSON3.Object
    else
        error("Cannot Find CID of the species $cname.")
    end
end

function get_cids(cname::AbstractString)
    identifier_list = get_cids_from_cname(cname)[:IdentifierList]::JSON3.Object
    cids = identifier_list[:CID]::JSON3.Array
    return convert(Vector{Int}, cids)
end

function get_json_from_cname(cname::AbstractString; verbose = false)
    cname = HTTP.escapeuri(cname)
    input_url = "$(PUG_URL)/compound/name/$(cname)/record/JSON/" #?record_type=3d"
    verbose && @info input_url
    res = pubchem_get(input_url)
    if res.status == 200
        return JSON3.read(String(res.body))
    else
        error("Cannot Find CID of the species $cname.")
    end
end

function get_json_and_view_from_cname(cname::AbstractString; kwargs...)
    cname = HTTP.escapeuri(cname)
    input_url = "$(PUG_URL)/compound/name/$(cname)/record/JSON/" #?record_type=3d" # FIX
    return get_json_and_view(input_url; kwargs...)
end

function get_json_and_view_from_cid(cid; kwargs...)
    cid = HTTP.escapeuri(cid)
    input_url = "$(PUG_URL)/compound/cid/$(cid)/record/JSON/" #?record_type=3d" # FIX
    return get_json_and_view(input_url; kwargs...)
end

compound_url(cid::AbstractString) = joinpath(PC_ROOT, "compound/$cid")
compound_url(s) = compound_url(string(get_cid(s)))
compound_fns(cid) = joinpath(COMPOUNDS_DIR, string(cid)) .* ("/pug.json", "/pug_view.json")

function load_json_and_view_from_cid(cid)
    fns = compound_fns(cid)
    # all(isfile.(fns))
    return JSON3.read.(read.(fns))
end

function get_json_and_view(input_url; verbose = false)
    verbose && @info input_url
    res = pubchem_get(input_url)
    if res.status == 200
        j = JSON3.read(String(res.body))::JSON3.Object
        cid = (j.PC_Compounds::JSON3.Array)[1].id.id.cid
        input_url2 = "$(PUG_VIEW_URL)/data/compound/$(cid)/JSON"
        j2 = JSON3.read(String(pubchem_get(input_url2).body))::JSON3.Object
        return j, j2
    else
        error("Cannot Find record at $input_url.")
    end
end

function get_json_from_cid(cid; verbose = false)
    input_url = "$(PUG_URL)/compound/cid/$(cid)/record/JSON"
    verbose && @info input_url
    res = pubchem_get(input_url)
    if res.status == 200
        return JSON3.read(String(res.body))
    else
        error("Cannot Find CID with id $cid.")
    end
end

function compound_json_to_simplegraph(j)
    compound = j.PC_Compounds[1]
    atom_pairs = compound.atoms.aid .=> compound.atoms.element
    if haskey(compound, :bonds)
        bonds = compound.bonds
        bond_pairs = bonds.aid1 .=> bonds.aid2
    else
        bond_pairs = []
    end
    g = build_atom_graph(length(atom_pairs), bond_pairs)
    return g, atom_pairs
end

"""
    get_graph(s)

Return the atom-bond graph metadata attached to PubChem species `s`.

# Arguments

- `s`: A symbolic species with `AtomBondGraph` metadata.

# Returns

The `AtomBondGraph` metadata value associated with `s`.

# Errors

Throws an error when `s` is not recognized as a PubChem species.
"""
get_graph(s) = isspecies(s) ? getmetadata(s, AtomBondGraph) : error("no graph for var $s")

"""
    get_charge(s)

Return the formal charge stored in the PubChem species metadata for `s`.

# Arguments

- `s`: A symbolic PubChem species with compound-charge metadata.

# Returns

The integer formal charge associated with `s`.

# Errors

Throws an error when `s` is not recognized as a PubChem species.
"""
function get_charge(s)
    return isspecies(s) ? getmetadata(s, CompoundCharge).charge : error("no charge for var $s")
end

function get_reaction(eq)
    x = parse_rhea_equation(eq)
    return Reaction(1, x[1], x[2])
    # balance(x[1], x[2])
end

"""
    get_cid(s)

Return the PubChem compound identifier attached to species `s`.

# Arguments

- `s`: A symbolic PubChem species with `Compound` metadata.

# Returns

The integer PubChem compound identifier stored in `s`.
"""
function get_cid(s)
    return getmetadata(s, Compound).cid
end

function get_j(s)
    return getmetadata(s, Compound).json.PC_Compounds[1]
end

function get_jview(s)
    return getmetadata(s, Compound).json_view.Record
end

"""
    get_name(s)

Return the PubChem compound name attached to species `s`.

# Arguments

- `s`: A symbolic PubChem species with `Compound` metadata.

# Returns

The compound name stored in the `Compound` metadata for `s`.
"""
function get_name(s)
    return getmetadata(s, Compound).name
end

function get_mass(s)
    j = get_j(s)
    for p in j.props
        if p.urn["label"] == "Mass" && p.urn["name"] == "Exact"
            return parse(Float64, p.value["sval"])
        end
    end
    error("not found")
end

"""
I may want to just compute a molecular formula from the graph
"""
function get_molecular_formula(s)
    jv = get_jview(s)
    for sec in jv.Section
        if sec.TOCHeading == "Names and Identifiers"
            for sec2 in sec.Section
                if sec2.TOCHeading == "Molecular Formula"
                    return sec2.Information[1].Value.StringWithMarkup[1].String
                end
            end
        end
    end
    error("not found")
end
val_from_sec(s) = s.Information[1].Value.StringWithMarkup[1].String

function get_smiles(s)
    jv = get_jview(s)
    for sec in jv.Section
        if sec.TOCHeading == "Names and Identifiers"
            for sec2 in sec.Section
                if sec2.TOCHeading == "Computed Descriptors"
                    for sec3 in sec2.Section
                        if sec3.TOCHeading == "Canonical SMILES"
                            return sec3.Information[1].Value.StringWithMarkup[1].String
                        end
                    end
                end
            end
        end
    end
    error("not found")
end

function get_chebi_id(csym)
    cid = get_cid(csym)
    input_url = "$PUG_VIEW_URL/data/compound/$cid/JSON/?heading=Biochemical+Reactions"
    res = pubchem_get(input_url)
    j = JSON3.read(String(res.body))::JSON3.Object
    record = j[:Record]::JSON3.Object
    reference = record[:Reference]::JSON3.Array
    return reference[1][:SourceID]
end

"""
fix this, its misleading because it doesn't return a bool
"""
function is_mass_conserved(rxn)
    return netmass(rxn) == 0
end

function netmass(rxn)
    subs, prods = rxn_masses(rxn)
    return prods - subs
end

function rxn_masses(rxn)
    subs = sum(rxn.substoich .* get_mass.(rxn.substrates))
    prods = sum(rxn.prodstoich .* get_mass.(rxn.products))
    return subs, prods
end

"""
    pubchem_search(s)

Open a PubChem search for query `s` in the system default browser.

# Arguments

- `s`: A string or other value that can be interpolated into a PubChem search
  query.

# Returns

`true` when the platform-specific browser command is started successfully, and
`false` when the platform is unsupported or the command fails.
"""
pubchem_search(s) = open_in_default_browser(joinpath(PC_ROOT, "#query=$s"))
