using PubChemReactions, HTTP, Test

struct ProtocolProbe <: AbstractString end

function HTTP.request(
        method::AbstractString, ::ProtocolProbe, ::Union{Nothing, AbstractVector} = nothing, ::Nothing = nothing;
        protocol = :auto, kwargs...
    )
    return (method, protocol)
end

@testset "pubchem_get defaults to HTTP/1.1" begin
    @test PubChemReactions.pubchem_get(ProtocolProbe()) == ("GET", :h1)
end

# Local stand-in for PubChem: answers 503 while "throttled", like PubChem does under load.
function with_server(f, handler)
    server = HTTP.serve!(handler, "127.0.0.1", 0)
    return try
        f("http://127.0.0.1:$(HTTP.port(server))")
    finally
        close(server)
    end
end

@testset "pubchem_get outlasts a multi-second 503 throttling window" begin
    first_hit = Ref(NaN)
    handler = function (_)
        isnan(first_hit[]) && (first_hit[] = time())
        return time() - first_hit[] < 3.0 ? HTTP.Response(503, "busy") : HTTP.Response(200, "ok")
    end
    with_server(handler) do url
        res = PubChemReactions.pubchem_get(url)
        @test res.status == 200
        @test String(res.body) == "ok"
    end
end

# Fast retry schedule for the 404 tests: the production budget (n = 6, 2-60 s)
# would take ~2 min to exhaust; two retries are enough to prove retry-then-return.
fastdelays = ExponentialBackOff(; n = 2, first_delay = 0.001, max_delay = 0.01)

@testset "pubchem_get recovers from a transient 404" begin
    hits = Ref(0)
    handler = function (_)
        hits[] += 1
        return hits[] < 3 ? HTTP.Response(404, "transient") : HTTP.Response(200, "ok")
    end
    with_server(handler) do url
        res = PubChemReactions.pubchem_get(url; delays = fastdelays)
        @test res.status == 200
        @test String(res.body) == "ok"
        @test hits[] == 3
    end
end

@testset "pubchem_get still errors on a persistent 404" begin
    hits = Ref(0)
    with_server(_ -> (hits[] += 1; HTTP.Response(404, "not found"))) do url
        @test_throws HTTP.StatusError PubChemReactions.pubchem_get(url; delays = fastdelays)
        @test hits[] == 3
    end
end
