using HTTP, Oxygen

building_package_image() = ccall(:jl_generating_output, Cint, ()) == 1

function precompile_handler(handler::Function)
    for m in methods(handler)
        precompile(Tuple{typeof(handler), m.sig.parameters[2:end]...})
    end
end

function register_undocumented(method::String, path::String, handler::Function)
    building_package_image() && precompile_handler(handler)
    ctx = Oxygen.CONTEXT[]
    Oxygen.Core.register_internal(ctx, ctx.service.router, method, path, handler)
end

macro get(path, handler)
    :(register_undocumented("GET", $(esc(path)), $(esc(handler))))
end

macro post(path, handler)
    :(register_undocumented("POST", $(esc(path)), $(esc(handler))))
end

macro put(path, handler)
    :(register_undocumented("PUT", $(esc(path)), $(esc(handler))))
end

macro patch(path, handler)
    :(register_undocumented("PATCH", $(esc(path)), $(esc(handler))))
end

macro delete(path, handler)
    :(register_undocumented("DELETE", $(esc(path)), $(esc(handler))))
end

macro stream(path, handler)
    :(register_undocumented("STREAM", $(esc(path)), $(esc(handler))))
end
