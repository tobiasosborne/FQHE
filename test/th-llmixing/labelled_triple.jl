# Independent check of the disputed m=5 doublet. Keep labelled single-particle
# guiding occupations throughout. Only the elementary two-oscillator overlap
# and radial integral are shared, using Fourier quadrature for the latter.
function labelled_doublet(K)
    shells(L)=[(i,j,L-i-j) for i in 0:L for j in 0:L-i]
    function monomial(A,B)
        state=Dict((0,0,0)=>1.)
        for direction in vcat(fill([1,1,-2]/sqrt(6),A), fill([1,-1,0]/sqrt(2),B))
            next=Dict{NTuple{3,Int},Float64}()
            for (g,w) in state, i in 1:3
                out=Base.setindex(g,g[i]+1,i)
                next[out]=get(next,out,0.)+w*direction[i]*sqrt(out[i])
            end
            state=next
        end
        return [state[g] for g in shells(A+B)]
    end
    u=normalize(monomial(4,1)+2monomial(2,3)+monomial(0,5))
    v=monomial(4,1)-3monomial(2,3)
    input=hcat(u,normalize(v-dot(u,v)*u))
    result=zeros(2,2)
    for d in -1:K
        d==0 && continue
        outs=shells(5+d)
        # |1,1> has CM/relative cyclotron components (2,0) and (0,2).
        vertex=[sum((l==0 ? 1 : -1)/sqrt(2)*LLMixing.rel_overlap(2+d,1,l+d)*
                    radial(l,j,d,one) for l in (0,2) if l+d>=0) for j in 0:5]
        for i in 1:3
            channels=Matrix{Float64}[]
            for j in setdiff(1:3,[i])
                spectator=6-i-j
                block=zeros(length(outs),2)
                for (idx,g) in enumerate(shells(5)), (outidx,h) in enumerate(outs)
                    h[spectator]==g[spectator] || continue
                    L=g[i]+g[j]
                    amp=sum(LLMixing.rel_overlap(L,g[j],r)*vertex[r+1]*
                            LLMixing.rel_overlap(L+d,h[j],r+d)
                            for r in max(0,-d):L; init=0.)
                    block[outidx,:] .+= amp.*input[idx,:]
                end
                push!(channels,block)
            end
            cross=channels[1]'*channels[2]
            result .-= (cross+cross')/d
        end
    end
    return result
end
