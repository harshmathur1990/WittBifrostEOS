using Test, WittBifrostEOS, Libdl

@testset "Native hydrogen forward AD" begin
    context=WittCtx(default_pf_file()); derivative=WittDifferentialContext(context)
    function primal(t,p)
        lower=zeros(1); neutral=zeros(1)
        status=ccall(Libdl.dlsym(libwitt_handle(),:witt_kurucz_populations),Cint,
            (Ptr{Cvoid},Ptr{Cdouble},Ptr{Cdouble},Cint,Cint,Cdouble,Cdouble,Ptr{Cdouble},Ptr{Cdouble},Csize_t),
            context.ptr,[t],[p],26,0,0.0,1.0,lower,neutral,1)
        status==0 || error("primal hydrogen failed")
        state,code=witt_state(context,t,p); partials=zeros(17)
        _,_,ok=witt_partials!(partials,context,t,p,state.pe*10)
        ok==0 && code==0 || error("primal EOS failed")
        [neutral[1],partials[2]*1e6]
    end
    for (t,p) in ((4500.,10000.),(6000.,1000.),(9000.,100.),(20000.,10.))
        d=hydrogen_with_derivatives(derivative,t,p)
        @test collect(d[[1,4]])≈primal(t,p) rtol=1e-10
        ht=1e-4*t; hp=1e-4*p
        @test collect(d[[2,5]])≈(primal(t+ht,p).-primal(t-ht,p))./(2ht) rtol=3e-4
        @test collect(d[[3,6]])≈(primal(t,p+hp).-primal(t,p-hp))./(2hp) rtol=3e-4
    end
    @test_throws InvalidInput hydrogen_with_derivatives(derivative,-1.,1.)
    # no allocation per call: it is evaluated at every grid point of every column
    bytes(c)=(hydrogen_with_derivatives(c,6000.,1e3);@allocated hydrogen_with_derivatives(c,6000.,1e3))
    @test bytes(derivative)==0
end
