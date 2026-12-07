const _WITT_DIFFERENTIAL_LIBRARY=Ref{Ptr{Cvoid}}(C_NULL)
const _WITT_DIFFERENTIAL_LOCK=ReentrantLock()

"""Build forward AD of the installed, pinned Wittmann scalar source; no perturbed EOS calls."""
function _witt_differential_library()
    lock(_WITT_DIFFERENTIAL_LOCK) do
        _WITT_DIFFERENTIAL_LIBRARY[]!=C_NULL && return _WITT_DIFFERENTIAL_LIBRARY[]
        source=joinpath(dirname(@__DIR__),"deps","witt","witt_shim.cpp")
        code=read(source,String)
        occursin("FIX_GASC_H2 = true",code) || error("analytic Wittmann derivatives require the corrected upstream EOS")
        start=findfirst("struct Element {",code)
        finish=findfirst("\nint witt_ne(",code)
        start===nothing || finish===nothing ? error("unrecognized upstream Wittmann scalar source") : nothing
        # Keep constants and binary partition-file readers in double precision. Only the scalar EOS implementation
        # and its storage become dual numbers; every branch and iteration still follows the primal implementation.
        scalar=replace(code[first(start):first(finish)-1],r"\bdouble\b"=>"WittDifferential")
        for name in ("exp","log","log10","abs","sqrt","pow","isfinite")
            scalar=replace(scalar,"std::"*name*"("=>"witt_ad_"*name*"(")
        end
        generated=code[1:first(start)-1]*scalar*"\n} // namespace\n"*raw"""
extern "C" void* witt_forward_ad_new(const char* path,double precision,int maxit,const double* abund) {
    try {
        WittDifferential values[99];
        if(abund) for(int i=0;i<99;++i) values[i]=abund[i];
        return new WittEOS(path,precision,maxit,abund ? values:nullptr);
    } catch(...) { return nullptr; }
}
extern "C" void witt_forward_ad_free(void* ptr) { delete static_cast<WittEOS*>(ptr); }
extern "C" int witt_forward_ad_hydrogen(void* ptr, double t, double p, double* out) {
    try {
        auto& eos=*static_cast<WittEOS*>(ptr);
        WittDifferential T(t,1,0), P(p,0,1),rho,xna,ne,n[17];
        eos.continuum_state_si(T,P,rho,xna,ne,n);
        auto h=eos.neutral_hydrogen_m3(T,P), proton=n[1]*1e6;
        out[0]=h.value;out[1]=h.dt;out[2]=h.dp;
        out[3]=proton.value;out[4]=proton.dt;out[5]=proton.dp;
        return witt_ad_isfinite(h)&&witt_ad_isfinite(proton) ? 0:2;
    } catch(...) { return 1; }
}
"""
        header=joinpath(@__DIR__,"..","deps","witt","witt_differential.hpp")
        digest=bytes2hex(SHA.sha256(generated*read(header,String)))
        directory=joinpath(tempdir(),"witt-forward-ad-"*digest[1:16]); mkpath(directory)
        library=joinpath(directory,"libwitt_forward_ad."*Libdl.dlext)
        if !isfile(library)
            # Each builder owns its source/output files. The final rename is atomic,
            # including when MPI ranks on different nodes share a job TMPDIR.
            mktempdir(directory;prefix="build-") do staging
                input=joinpath(staging,"witt_ad.cpp"); write(input,generated)
                compiler=get(ENV,"CXX","g++")
                temporary=joinpath(staging,"libwitt_forward_ad."*Libdl.dlext)
                run(`$compiler -O2 -std=c++17 -fPIC -shared -fno-fast-math -ffp-contract=off -include $header -o $temporary $input`)
                Base.Filesystem.rename(temporary,library)
            end
        end
        _WITT_DIFFERENTIAL_LIBRARY[]=Libdl.dlopen(library)
    end
end


"""Forward-AD version of a Wittmann context, retaining its partition functions, abundances and tolerances."""
mutable struct WittDifferentialContext
    handle::Ptr{Cvoid}
    ptr::Ptr{Cvoid}
    hydrogen::Ptr{Cvoid}   # witt_forward_ad_hydrogen, resolved once: callers evaluate it per grid point
end
function WittDifferentialContext(context::WittCtx)
    handle=_witt_differential_library()
    abund=context.log_abund
    pointer_abund=abund===nothing ? C_NULL : pointer(abund)
    ptr=GC.@preserve abund ccall(Libdl.dlsym(handle,:witt_forward_ad_new),Ptr{Cvoid},
        (Cstring,Cdouble,Cint,Ptr{Cdouble}),context.pf_path,context.prec,context.maxit,pointer_abund)
    ptr==C_NULL && invalid("cannot initialize differentiable Wittmann EOS")
    result=WittDifferentialContext(handle,ptr,Libdl.dlsym(handle,:witt_forward_ad_hydrogen))
    finalizer(result) do value
        value.ptr==C_NULL || ccall(Libdl.dlsym(value.handle,:witt_forward_ad_free),Cvoid,(Ptr{Cvoid},),value.ptr)
        value.ptr=C_NULL
    end
    result
end
WittDifferentialContext(path::AbstractString=default_pf_file();kwargs...)=WittDifferentialContext(WittCtx(path;kwargs...))

"""Neutral hydrogen and proton values and exact forward-AD derivatives in SI units.
Returns (nHI, d(nHI)/dT, d(nHI)/dP, np, d(np)/dT, d(np)/dP). No finite differences.
Derivatives follow the converged native iterations and their active branches.
Allocates nothing: the result is a tuple, written by the native code into a stack `Ref`, and the function pointer is
resolved once with the context (callers evaluate this per grid point, inside derivative loops).
"""
function hydrogen_with_derivatives(context::WittDifferentialContext,T::Real,P::Real)
    isfinite(T) && isfinite(P) && T>0 && P>0 || invalid("temperature and pressure must be finite and positive")
    output=Ref{NTuple{6,Float64}}()
    status=ccall(context.hydrogen,Cint,(Ptr{Cvoid},Cdouble,Cdouble,Ref{NTuple{6,Float64}}),context.ptr,T,P,output)
    status==0 || invalid("differentiable hydrogen EOS failed at T=$T P=$P")
    output[]
end
