using Test, LinearAlgebra
BLAS.set_num_threads(1)
const ROOT=normpath(joinpath(@__DIR__,"..",".."))
include(joinpath(ROOT,"src","th-llmixing","th-llmixing.jl"))
using .LLMixing
include("labelled_triple.jl")

@testset "Exact pair, core and connected-cluster checks" begin
    @test radial(0,0,0) ≈ sqrt(π)/2
    @test radial(0,0,1) ≈ sqrt(π)/4
    exact = 2Float64(Base.MathConstants.catalan) - π*log(2)
    @test exact ≈ -0.345654901949 atol=5e-13
    lll = pair_coefficients(0,0; K=262144)
    @test 0 < only(lll.total)-exact <= only(lll.particle_tail_bound)
    @test_throws ArgumentError pair_coefficients(0,172;K=1)
    @test_throws ArgumentError three_body(0,69;K=8)
    for m in 0:9, a in 0:2, d in (0,1,7)
        @test radial(a,m,d,one) ≈ radial(a,m,d) atol=2e-12
        @test radial(a+d,m+d,-d)==radial(a,m,d)
    end
    # A two-element core can scatter as a pair; adding the active orbital
    # blocks a final state. The resulting chemical potential reverses that shift.
    levels=[0,0,1,2]
    amp(a,b,i,j)=((a,b)==(3,4) && (i,j)==(1,2)) ? 2.0 : 0.0
    @test reference_shift(levels,[1,2],amp) ≈ -4/3
    @test reference_shift(levels,[1,2,3],amp)==0
    # Opposite spectator amplitudes cancel before squaring for a single substitution.
    function singles(a,b,i,j)
        a==4 && i==1 && b==j && return (j==2 ? 1. : j==3 ? -1. : 0.)
        return 0.
    end
    @test reference_shift([0,0,0,1],[1,2,3],singles)==0
    @test reference_shift([0,0,0,1],[1,2],singles)==-1
    @test_throws ArgumentError three_body(0,2,3)
    J=three_body(1,5,1;K=12).matrix
    @test J ≈ labelled_doublet(12) atol=1e-12
    @test J[2,2]<0
    @test three_body(1,5,1;K=36).matrix ≈ J atol=three_tail_bound(1,5,12)
    @test three_body(1,3;F=q->0.5).matrix ≈ three_body(1,3).matrix/4
end

@testset "Cutoffs, continuous form factors and quadrature" begin
    for F in (coulomb,square_well(2.)), n in (0,1)
        p=pair_coefficients(n,9;F,K=32,T=40,nq=80,ntheta=96)
        high=pair_coefficients(n,9;F,K=160,T=54,nq=108,ntheta=144)
        @test all(p.particle .>= high.particle .- 1e-12)
        @test all(abs.(p.particle.-high.particle) .<= p.particle_tail_bound .+ 1e-12)
        for key in (:bubble,:exchange,:vertex)
            @test maximum(abs.(p[key]-high[key])) < 2e-9
        end
    end
    @test square_well(0)(1)==1
    @test square_well(3)(0)==1
end

include("comparison.jl")
@testset "Published tables, including documented discrepancies" begin
    calc=comparison_values()
    ground=ground_values(ROOT)
    data=CSV.File(joinpath(@__DIR__,"tables.csv"))
    python=joinpath(ROOT,".venv","bin","python")
    pn_script=joinpath(@__DIR__,"pn_vertices.py")
    pn_pairs=CSV.File(read(`$python $pn_script`);header=[:m,:value])
    well_script=joinpath(@__DIR__,"virtual_subbands.py")
    wells=CSV.File(read(`$python $well_script`);header=[:w,:frozen,:full,:bound])
    sr100=pair_coefficients(0,9;K=100).total
    for r in data
        @testset "$(r.source) $(r.table) $(r.quantity) n=$(r.n) m=$(r.m) w=$(r.width) S2=$(r.twice_spin) $(r.i),$(r.j)" begin
            v,b=calc(r)
            published=published_value(r,ground)
            @test published==r.published
            # Reproduce the signed audit at the stated finite cutoffs.
            @test v-published ≈ r.residual atol=2e-9 rtol=0
            rounding=0.5*10.0^(-r.digits)
            if r.source=="PN"
                if r.width==0
                    @test r.pn_audit==(abs(v-published)<=rounding ? "same_model_match" : "same_model_unresolved")
                    if r.table=="I" && r.n==1
                        p=pn_pairs[r.m+1]
                        @test p.m==r.m
                        @test p.value ≈ v atol=5e-11
                        @test p.value ≈ r.independent_value atol=1e-12
                        @test abs(p.value-published)>rounding+b
                    end
                elseif r.table=="I" && r.n==0 && r.m==0 && r.width in (1,2)
                    s=wells[r.width]
                    @test r.pn_audit=="unresolved_subband_sign"
                    @test s.w==r.width
                    @test v-b <= s.frozen <= v
                    @test s.full < s.frozen < published-rounding
                    @test s.full ≈ r.independent_value atol=2e-12
                    @test s.bound ≈ r.independent_tail_bound atol=1e-12
                    @test 0 < s.bound < 1e-5
                else
                    @test r.pn_audit=="model_comparison"
                end
            end
            if r.source=="SR" && r.quantity=="pair_diff_analytic" && r.n==0
                @test abs(sr100[r.m+1]-sr100[2]-published) <= rounding
            end
            if r.comparison=="within_printed_rounding"
                @test abs(v-published)+b <= rounding
            elseif r.comparison=="outside_printed_rounding"
                @test abs(v-published)-b > rounding
            else
                @test abs(abs(v-published)-rounding) <= b
            end
        end
    end
end

# Reconcile the independent dictionary-level planar projection, where available.
other=joinpath(ROOT,"src","th-pseudopotentials","th-pseudopotentials.jl")
if isfile(other)
    include(other)
    @testset "Independent bare projection" begin
        for n in 0:1, m in 0:9, w in (0.,2.)
            F=square_well(w)
            bare = n==0 ? radial(0,m,0,F) : (radial(0,m,0,F)+radial(2,m,0,F))/2
            @test bare ≈ Pseudopotentials.plane_pp(m,n,q->Pseudopotentials.square_well(w*q)) atol=2e-11
        end
    end
end
