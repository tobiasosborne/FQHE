using CSV

# Each evaluation is shared across printed entries and sources.
function comparison_values()
    pairs=Dict()
    triples=Dict()
    function pair(n,w,majority=false)
        get!(pairs,(n,w,majority)) do
            pair_coefficients(n,9; F=square_well(w), flavors=(n==1 ? 2 : Int(majority)),
                              K=(w==0 ? 262144 : 1024))
        end
    end
    function triple(n,w,m,s)
        get!(triples,(n,w,m,s)) do
            three_body(n,m,s; F=square_well(w),K=36).matrix
        end
    end
    function value(r)
        k=String(r.quantity); n=r.n; m=r.m; w=r.width
        if startswith(k,"triple")
            v=triple(n,w,m,r.twice_spin)[r.i,r.j]
            b=three_tail_bound(n,m,36)
            if startswith(k,"triple_diff")
                v-=triple(n,w,3,r.twice_spin)[1,1]
                b+=three_tail_bound(n,3,36)
            end
        elseif k=="bare"
            v=n==0 ? radial(0,m,0) : (radial(0,m,0)+radial(2,m,0))/2
            b=0.
        else
            p=pair(n,w,endswith(k,"majority"))
            field=startswith(k,"pair_diff") ? :total : Symbol(first(split(k,"_")))
            v=p[field][m+1]
            b=field in (:particle,:total) ? p.particle_tail_bound[m+1] : 0.
            field in (:particle,:holes) || (b+=p.sea_tail_bound)
            if startswith(k,"pair_diff")
                v-=p.total[2]
                b+=p.particle_tail_bound[2]+p.sea_tail_bound
            end
        end
        return v,b
    end
    return value
end

function ground_values(root)
    path=joinpath(root,"ground-truth","thickness-llmixing.csv")
    isfile(path) || return Dict()
    return Dict(String(r.id)=>r for r in CSV.File(path;types=String))
end

function published_value(r, ground)
    ismissing(r.ground_id) && return r.published
    id,field=first(split(r.ground_id,"/")), last(split(r.ground_id,"/"))
    # The local transcription supplies any entry absent in the shared table.
    haskey(ground,id) || return r.published
    g=ground[id]
    if field=="notes"
        return parse(Float64,match(r"Analytic column: ([+-]?\d+\.\d+)",g.notes)[1])
    end
    return parse(Float64,g.value)
end
