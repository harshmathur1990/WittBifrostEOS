using Test
@testset "Concurrent native AD cache publication" begin
    mktempdir() do directory
        code="using WittBifrostEOS; c=WittDifferentialContext(); a=hydrogen_with_derivatives(c,5778.,1e4); @assert all(isfinite,a) && a[1]>0 && a[4]>0"
        command=`$(Base.julia_cmd()) --startup-file=no --project=$(dirname(@__DIR__)) -e $code`
        processes=[run(addenv(command,"TMPDIR"=>directory);wait=false) for _ in 1:4]
        for process in processes
            wait(process)
            @test success(process)
        end
        caches=filter(name->startswith(name,"witt-forward-ad-"),readdir(directory))
        @test length(caches)==1
        @test isempty(filter(name->startswith(name,"build-"),readdir(joinpath(directory,only(caches)))))
    end
end
