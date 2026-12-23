
@testset "Data Prep" verbose= true begin
    E = round(1e5 * rand() + 1e5; sigdigits = 2)

    strain = LinRange(0, 1e-2, 10)
    stress = E .* strain

    data = (;strain , stress)

    @test SS.get_modulus(data; sigdigits = 2) ≈ E

    Ebrk = SS.bracket_modulus(data)
    @test Ebrk[1] ≈ Ebrk[2] ≈ E


    circ = SS.true_to_engineering(SS.engineering_to_true(data))
    @test all(circ.strain .≈ data.strain)
    @test all(circ.stress .≈ data.stress)

    circ = SS.engineering_to_true(SS.true_to_engineering(data))
    @test all(circ.strain .≈ data.strain)
    @test all(circ.stress .≈ data.stress)


    Etan = 1e-2 * E
    sy = 200
    ey = sy/ E
    data = (;strain = [0.0, 0.001, ey, 0.1, 0.2],
            stress = [0.0, E * 1e-3, sy, Etan * (0.1 - ey), Etan * (0.2 - ey)])

    hardening = SS.get_hardening_portion(data, E)
    @test length(hardening.strain) == 2

    Ebrk2 = SS.bracket_modulus(data;sigdigits =2)

    @test Ebrk2.Emax ≈ E
    @test Ebrk2.Emin <= E <= Ebrk2.Emax


    offset = 2e-3

    hardening = SS.get_hardening_portion(data, E; offset)
    @test issorted(hardening.strain)
    @test begin
        val = true
        etotal = view(data.strain, (length(data.strain)-length(hardening.strain)+1) : length(data.strain))
        for (epl, sef, et)  in zip(hardening.strain, hardening.stress, etotal)
            eel = sef / E
            if !(et == (eel + epl))
                val = false
                @info " ϵt = $(et), ϵpl = $epl, ϵel = $eel"
                break
            end
        end 
        val
    end
    # @test (last(hardening.strain)  + (last(hardening.stress) / E) - last(data.strain)) ≈ 0
    @test hardening.stress[1] == data.stress[4]


    #toein stuff
    cut = 1e-2
    toein = SS.toein_compensate(data; cut_strain = cut)
    @test issorted(toein.strain)
    @test first(toein.strain) ≈ 0 && first(toein.stress) ≈ 0 #after toein operation, stress strain should start at 0

    nl = length(toein.stress)
    @test all(data.stress[end-nl+2:end] .== toein.stress[2:end])  #should not modify stress values after the cut
    @test all(data.strain[end-nl+2:end] .>= cut) # strain after cut
    ncut = length(data.strain) - nl
    @test all(data.strain[1:ncut] .< cut) #strain before cut should be < cut

end

@testset "State Pipeline" begin
    strain = collect(LinRange(0.0, 0.1, 50))
    stress = @. 100.0 * strain^0.16
    ds = SS.CurveDataset(; id = 1, raw_strain = strain, raw_stress = stress)
    state = SS.AppState(; datasets = [ds])
    SS.update_dirty!(state)

    @test !ds.dirty_true_stress
    @test !ds.dirty_modulus
    @test !ds.dirty_hardening_portion
    @test !ds.dirty_fit
    @test !isempty(ds.true_strain)
    @test !isempty(ds.hard_strain)
    @test ds.hardening_fitter !== nothing
    @test !isempty(ds.fit_status_text)

    precomp_state = SS.launch_gui(; precompile_run = true)
    @test precomp_state isa SS.AppState
    @test length(precomp_state.datasets) == 1
    @test !isempty(precomp_state.datasets[1].fit_status_text)
end

@testset "Bezier & Import & Export" begin
    state = SS.make_initial_state()
    ds = SS.active_dataset(state)
    bs = SS.init_bezier_state(ds)
    @test length(bs.control_points) == 4

    SS.add_bezier_segment!(bs.control_points, SVector{2, Float64}(0.5, 0.5))
    @test length(bs.control_points) == 7

    SS.move_control_vertices!(bs.control_points, 4, SVector{2, Float64}(0.5, 0.6))
    @test bs.control_points[4] == SVector{2, Float64}(0.5, 0.6)

    SS.remove_bezier_segment!(bs.control_points, SVector{2, Float64}(0.5, 0.5))
    @test length(bs.control_points) == 4

    SS.apply_bezier_to_dataset!(ds, bs)
    @test ds.dirty_true_stress
    SS.update_dirty!(state)
    @test !ds.dirty_true_stress
    @test length(ds.base_strain) > 10

    # Import modal & commit
    csv_path = joinpath(@__DIR__, "..", "assets", "DC04_QS.csv")
    if isfile(csv_path)
        @test SS.open_import_modal!(state, csv_path)
        @test state.import_modal !== nothing
        SS.clean_import_data!(state.import_modal)
        new_ds = SS.commit_import!(state, state.import_modal)
        @test state.import_modal === nothing
        @test length(state.datasets) == 2
        @test state.active_dataset_idx == 2
        SS.update_dirty!(state)
        @test !isempty(new_ds.fit_status_text)
    end

    # CSV export
    mktempdir() do tmpdir
        SS.export_dataset_csv(ds, tmpdir, 50, ',')
        @test isfile(joinpath(tmpdir, "$(ds.name)_hardening.csv"))
        @test isfile(joinpath(tmpdir, "$(ds.name)_true_stress.csv"))
    end
end
        