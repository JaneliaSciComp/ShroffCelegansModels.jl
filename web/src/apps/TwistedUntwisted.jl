"""
    TwistedUntwisted

Submodule for the twisted / untwisted single-embryo viewer (deployment container
`twisted-untwisted`, port 9402). Renders `twisted_untwisted_embryo` for one
dataset per route (`/<group>/<index>`), with `?annotation=<cell>&timepoint=<tp>`
query parameters for the initial state, mirrored back into the URL.

Unlike the launch-script apps this one needs no averaged models: it reads the
dataset list from the package config only, and builds per-timepoint spline
models on demand.
"""
module TwistedUntwisted

using WGLMakie
using Bonito
using Bonito: Session
using HTTP
using URIs
using ShroffCelegansModels

const PORT = 9402
const PROXY_PATH = "twisted_untwisted"

function _datasets()
    _, _, datasets = ShroffCelegansModels.read_config_json(ShroffCelegansModels.config_path)
    return datasets
end

function _menu(datasets)
    DOM.div(
        DOM.h2("Twisted / untwisted embryo viewer"),
        DOM.ul(map(sort!(collect(keys(datasets)))) do k
            DOM.li(k, DOM.ul(map(eachindex(datasets[k])) do i
                DOM.li(DOM.a(datasets[k][i].path, href = "/$PROXY_PATH/$k/$i"))
            end))
        end))
end

function build_server(datasets = _datasets())
    server = Server("0.0.0.0", PORT;
        proxy_url = "https://$(get(ENV, "SHROFF_HOST", "shroff-data.int.janelia.org"))/$PROXY_PATH/")
    route!(server, "/" => App(_menu(datasets)))
    for k in keys(datasets), i in eachindex(datasets[k])
        ds = datasets[k][i]
        @info "Creating route /$k/$i for dataset $(ds.path)"
        route!(server, "/$k/$i" => App(; title = "$k[$i]: Shroff C. elegans twisted/untwisted") do session::Session, request::HTTP.Request
            params = HTTP.URIs.queryparams(URI(request.target).query)
            listener = (a, tp) -> evaljs(session, js"""history.replaceState(null, "", "?annotation=" + $a + "&timepoint=" + $tp);""")
            return ShroffCelegansModels.twisted_untwisted_embryo(
                ds;
                initial_timepoint = parse(Int, get(params, "timepoint", "0")),
                initial_annotation = get(params, "annotation", nothing),
                state_listener = listener,
            )
        end)
    end
    return server
end

function main()
    datasets = _datasets()
    WGLMakie.activate!(; resize_to = :body)
    @info "Launching server!" port = PORT
    server = build_server(datasets)
    if isinteractive()
        println("Press enter to quit")
        readline()
    else
        wait(server)
    end
end

end # module TwistedUntwisted
