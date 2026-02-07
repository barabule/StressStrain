

function alt_gui(;fn = "assets/toein_pp.txt")


    fig = Figure(size = (800, 600))

    
    AX_CRV = Axis(fig[1,1], 
            xlabel = "True Strain [-]",
            ylabel = "True Stress [MPa]",
            )

    deregister_interaction!(AX_CRV, :rectanglezoom)


    DF = CSV.read(fn, DataFrame)
        size(DF,2)>= 2 || return nothing #not enough columns found...
        
    
    initial_data = Observable((;strain = DF[:,1] .* 1e-2, 
                            stress = DF[:,2],
                            folder = dirname(fn)))
    INIT_PTS = Observable([Point2f(initial_data[].strain[i], initial_data[].stress[i]) for i in eachindex(initial_data[].strain)])
    
    on(initial_data) do data
        INIT_PTS[] = [Point2f(data.strain[i], data.stress[i]) for i in eachindex(data.strain)]
    end

    is_true_stress = Observable(true)


    TRUE_STRESS = Observable((;strain=initial_data[].strain, stress = initial_data[].stress))
    TT_PTS = Observable([Point2f(0,0)])
    on(TRUE_STRESS) do tt
        TT_PTS[] = [Point2f(tt.strain[i], tt.stress[i]) for i in eachindex(tt.strain)]
    end

    plt_rawdata = scatterlines!(AX_CRV, INIT_PTS,
                                marker = '●',
                                color = :grey60,
                                linewidth = 1.0,
                                )

    
    plt_true_stres = scatterlines!(AX_CRV, TT_PTS, 
                                marker = '●', 
                                color = :black,
                                linewidth = 2.0,)


    toein = Observable(0.0)
    elastic_range = Observable(0.5 * first(TRUE_STRESS[].strain) + 0.5 * last(TRUE_STRESS[].strain))
    cutoff = Observable(last(TRUE_STRESS[].strain))

    verticals = @lift [$toein, $elastic_range, $cutoff]


    E_mod = Observable(100.0)
   

    lin_crv = Observable([Point2f(0,0)])


    emod_line = lines!(AX_CRV, lin_crv, color = :red, linestyle = :dashdot)


    draggable_vlines = vlines!(AX_CRV, verticals, 
                                    color = [:black, :green, :red],
                                    linestyle = :dash)


    onany(initial_data, toein, cutoff, is_true_stress, elastic_range) do ss, toe, cut, istt ,elrange
        SS= (;strain = ss.strain, stress = ss.stress)
       if !istt
        SS = engineering_to_true(SS)
       end

       id1 = findfirst(s -> s>= toe, SS.strain)
       id2 = findfirst(s -> s>=cut, SS.strain)
       id3 = findfirst(s -> s>= elrange, SS.strain)

       el_strain = SS.strain[id1:id3]
       el_stress = SS.stress[id1:id3]
       A = [el_strain ones(eltype(el_strain), size(el_strain))]
       e_mod, sig_0 = A \ el_stress
       shift = sig_0 / e_mod

       TRUE_STRESS[] = (;strain = SS.strain[id1:id2] .+ shift, stress = SS.stress[id1:id2])
       E_mod[] = e_mod
       sigmax = maximum(TRUE_STRESS[].stress)
       epsi = LinRange(0, sigmax/e_mod, 10)
       sigi = epsi .* e_mod
       lin_crv[] = [Point2f(epsi[i], sigi[i]) for i in eachindex(epsi)]
    end



    dragged_index = Observable{Union{Nothing, Int}}(nothing)

    # Interaction for pressing the mouse button
    on(events(fig).mousebutton, priority = 10) do event
        # Only react to left mouse button press
        if event.button == Mouse.left && event.action == Mouse.press
            mouse_pos = Makie.mouseposition(AX_CRV.scene)
            @info "mouse press", mouse_pos
            dmin = Inf
            closest_idx = -1
            
            for idx in eachindex(verticals[])
                dist =  abs(mouse_pos[1] - verticals[][idx])
                
                if dist < dmin
                    dmin = dist
                    closest_idx = idx
                end

            end
            dragged_index[] = closest_idx
            @info "dragging $closest_idx"
            return Consume(true)
        end
        
        return Consume(false)
    end

    # Interaction for mouse movement (dragging)
    on(events(fig).mouseposition, priority = 10) do mp
        if dragged_index[] !== nothing && ispressed(fig, Mouse.left)
           
            new_data_pos = Makie.mouseposition(AX_CRV.scene)
           
            if dragged_index[] == 1 #toein
                toein[] = clamp(new_data_pos[1], 0.0, elastic_range[])
            elseif dragged_index[] == 2
                elastic_range[] = clamp(new_data_pos[1], toein[], cutoff[])
            elseif dragged_index[] == 3
                cutoff[] = clamp(new_data_pos[1], elastic_range[], last(TRUE_STRESS[].strain))
            end
            
            
            # Consume the event to prevent other interactions from running
            return Consume(true)
        end
        return Consume(false)
    end

    # Interaction for releasing the mouse button
    on(events(fig).mousebutton, priority = 10) do event
        if event.button == Mouse.left && event.action == Mouse.release
            # Stop dragging
            dragged_index[] = nothing
            return Consume(true)
        end
        return Consume(false)
    end




    display(fig)
end