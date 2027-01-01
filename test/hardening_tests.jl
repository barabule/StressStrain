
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

@testset "Import & Export" begin
    state = SS.make_initial_state()
    ds = SS.active_dataset(state)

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

@testset "Multi-Rate & Physics Constraints" begin
    ep = collect(LinRange(0.0, 0.2, 40))
    # Diagnostics
    mono_ok, _ = SS.check_monotonicity(t -> 100.0 + 50.0 * t^0.3, ep)
    @test mono_ok
    mono_bad, _ = SS.check_monotonicity(t -> 100.0 - 10.0 * t, ep)
    @test !mono_bad

    @test SS.count_inflections(t -> 100.0 + 50.0 * (1.0 - exp(-10.0 * t)), ep) == 0
    @test SS.count_inflections(t -> 100.0 + 10.0 * sin(50.0 * t), ep) >= 2

    # Joint multi-rate fitting with non-crossing & monotonicity
    s_lo = @. 150.0 * (0.005 + ep)^0.20
    s_hi = @. 165.0 * (0.005 + ep)^0.20
    # Deliberately perturb one point so raw curves cross slightly
    s_lo[end] = s_hi[end] + 2.0

    ds1 = SS.CurveDataset(; id = 1, name = "QS", strain_rate = 1e-3,
                          is_true_stress = true,
                          raw_strain = ep .+ (s_lo ./ 200_000.0), raw_stress = s_lo,
                          hardening_interpolant = SS.Swift)
    ds2 = SS.CurveDataset(; id = 2, name = "HR", strain_rate = 100.0,
                          is_true_stress = true,
                          raw_strain = ep .+ (s_hi ./ 200_000.0), raw_stress = s_hi,
                          hardening_interpolant = SS.Swift)

    state = SS.AppState(;
        material_name = "TestSteel",
        datasets = [ds1, ds2],
        joint_fit_mode = true,
        enforce_monotonicity = true,
        enforce_non_crossing = true,
    )
    SS.update_dirty!(state)

    @test ds1.is_monotonic
    @test ds2.is_monotonic
    @test state.rate_ordering_ok
    @test state.min_rate_gap >= -1e-6

    mktempdir() do tmpdir
        card_path = SS.export_multirate_card(state; folder = tmpdir, density = 50)
        @test isfile(card_path)
    end

    # Extreme toein/cutoff drag regression (should not throw AssertionError in get_modulus)
    ds1.toein = 0.095
    ds1.cutoff = 0.099
    ds1.dirty_true_stress = true
    SS.update_dirty!(state)
    @test isfinite(ds1.e_modulus) && ds1.e_modulus > 0

    # Spline knot-optimization (PCHIP / Akima) with evenly spaced points & monotonicity
    noisy_s = @. 150.0 * (0.005 + ep)^0.20 + 3.0 * sin(40.0 * ep)
    sp_data = (; strain = ep, stress = noisy_s)
    pchip_fit = SS.fit_constrained_hardening(PCHIPInterpolation, sp_data;
                                             enforce_monotonicity = true,
                                             spline_num_pts = 5)
    @test pchip_fit isa SS.FittedSplineHardening
    @test length(pchip_fit.x_knots) == 5
    @test issorted(pchip_fit.y_knots)
    mono_pchip, _ = SS.check_monotonicity(pchip_fit, ep)
    @test mono_pchip

    ispline_fit = SS.fit_constrained_hardening(SS.ISpline, sp_data;
                                               spline_num_pts = 6)
    @test ispline_fit isa SS.FittedISplineHardening
    @test length(ispline_fit.breaks) == 6
    @test all(ispline_fit.coeffs .>= 0)
    mono_ispline, _ = SS.check_monotonicity(ispline_fit, collect(LinRange(0.0, 0.4, 50)))
    @test mono_ispline

    # Joint multi-rate spline fitting (non-crossing)
    ds_sp1 = SS.CurveDataset(; id = 3, name = "SP_QS", strain_rate = 1e-3,
                             is_true_stress = true,
                             raw_strain = ep .+ (s_lo ./ 200_000.0), raw_stress = s_lo,
                             hardening_interpolant = PCHIPInterpolation,
                             spline_num_pts = 5)
    ds_sp2 = SS.CurveDataset(; id = 4, name = "SP_HR", strain_rate = 100.0,
                             is_true_stress = true,
                             raw_strain = ep .+ (s_hi ./ 200_000.0), raw_stress = s_hi,
                             hardening_interpolant = PCHIPInterpolation,
                             spline_num_pts = 5)
    sp_state = SS.AppState(;
        datasets = [ds_sp1, ds_sp2],
        joint_fit_mode = true,
        enforce_monotonicity = true,
        enforce_non_crossing = true,
    )
    SS.update_dirty!(sp_state)
    @test ds_sp1.is_monotonic && ds_sp2.is_monotonic
    @test sp_state.rate_ordering_ok

    # Extrapolation end-slope clamping to [0, Inf) for non-parametric curves
    dip_x = collect(LinRange(0.0, 0.2, 5))
    dip_y = [50.0, 70.0, 80.0, 85.0, 75.0]
    dip_itp = LinearInterpolation(dip_y, dip_x; extrapolation = ExtrapolationType.Linear)
    dip_fit = SS.FittedSplineHardening(LinearInterpolation, dip_itp, dip_x, dip_y)
    @test dip_fit.end_slope == 0.0
    @test dip_fit(0.4) == dip_fit(0.2)
end

@testset "UI State & Palette" begin
    @test length(SS.CURVE_PALETTE) == 12
    @test length(unique(SS.CURVE_PALETTE)) == 12
    # All colors should have moderate-to-dark luminance so they contrast well against the light plot background
    for c in SS.CURVE_PALETTE
        lum = 0.2126 * c[1] + 0.7152 * c[2] + 0.0722 * c[3]
        @test lum < 0.55
        @test c[4] == 1.0f0
    end

    st = SS.make_initial_state()
    @test st.show_toein == false
    @test st.datasets[1].color == SS.CURVE_PALETTE[1]
    @test !SS.move_dataset!(st, 1, 2)

    d1 = SS.CurveDataset(; id = 1, name = "A", raw_strain = [0.0, 0.1], raw_stress = [0.0, 100.0])
    d2 = SS.CurveDataset(; id = 2, name = "B", raw_strain = [0.0, 0.1], raw_stress = [0.0, 120.0])
    d3 = SS.CurveDataset(; id = 3, name = "C", raw_strain = [0.0, 0.1], raw_stress = [0.0, 140.0])
    st3 = SS.AppState(; datasets = [d1, d2, d3], active_dataset_idx = 2)
    @test SS.move_dataset!(st3, 2, 1)
    @test [d.name for d in st3.datasets] == ["B", "A", "C"]
    @test st3.active_dataset_idx == 1
    @test !SS.move_dataset!(st3, 1, 0)
    @test SS.move_dataset!(st3, 1, 2)
    @test [d.name for d in st3.datasets] == ["A", "B", "C"]
    @test st3.active_dataset_idx == 2

    @test st.show_true_stress_fit == true
    et, sf = SS.reconstructed_true_stress_curve(st.datasets[1], 50)
    @test length(et) == 51 && length(sf) == 51
    @test et[1] == 0.0 && sf[1] == 0.0
    @test et[2] ≈ sf[2] / st.datasets[1].e_modulus
    @test et[end] ≈ st.datasets[1].max_plastic_strain + sf[end] / st.datasets[1].e_modulus

    # Sort by strain rate (tie-break by name) and toggle ascending/descending
    s_a = SS.CurveDataset(; id = 1, name = "Beta", strain_rate = 10.0, raw_strain = [0.0, 0.1], raw_stress = [0.0, 100.0])
    s_b = SS.CurveDataset(; id = 2, name = "Alpha", strain_rate = 10.0, raw_strain = [0.0, 0.1], raw_stress = [0.0, 100.0])
    s_c = SS.CurveDataset(; id = 3, name = "QS", strain_rate = 0.01, raw_strain = [0.0, 0.1], raw_stress = [0.0, 100.0])
    st_sort = SS.AppState(; datasets = [s_a, s_b, s_c], active_dataset_idx = 1)
    @test SS.sort_datasets!(st_sort)
    @test [d.name for d in st_sort.datasets] == ["QS", "Alpha", "Beta"]
    @test SS.active_dataset(st_sort) === s_a
    @test SS.sort_datasets!(st_sort)
    @test [d.name for d in st_sort.datasets] == ["Alpha", "Beta", "QS"]
    @test SS.active_dataset(st_sort) === s_a
end

@testset "Material Card Export (LS-DYNA MAT_024)" begin
    sc_base = SS.unit_scales("mm", "s", "tonne")
    @test sc_base.density ≈ 1.0
    @test sc_base.strain_rate ≈ 1.0
    @test sc_base.stress ≈ 1.0

    sc_ms_kg = SS.unit_scales("mm", "ms", "kg")
    @test sc_ms_kg.density ≈ 1e3
    @test sc_ms_kg.strain_rate ≈ 1e-3
    @test sc_ms_kg.stress ≈ 1e-3

    ep = collect(LinRange(0.0, 0.2, 40))
    s1 = @. 200.0 + 300.0 * ep^0.3
    s2 = @. 240.0 + 320.0 * ep^0.3
    d1 = SS.CurveDataset(; id = 1, name = "QS", strain_rate = 1e-3, is_true_stress = true,
                         visible = true,
                         raw_strain = ep .+ s1 ./ 200_000.0, raw_stress = s1)
    d2 = SS.CurveDataset(; id = 2, name = "HR", strain_rate = 100.0, is_true_stress = true,
                         visible = false,
                         raw_strain = ep .+ s2 ./ 200_000.0, raw_stress = s2)
    st = SS.AppState(; material_name = "SteelTest", datasets = [d1, d2])
    SS.update_dirty!(st)

    tmpdir = mktempdir()
    card1 = SS.ExportCardModalState(;
        title = "Steel_Single",
        density = 7.85,
        mid = 10,
        cid_offset = 100,
        viscoplastic = true,
    )
    out1 = SS.export_material_card(st, card1; folder = tmpdir, density = 10)
    txt1 = read(out1, String)
    @test occursin("*MAT_PIECEWISE_LINEAR_PLASTICITY_TITLE", txt1)
    @test occursin("Steel_Single", txt1)
    @test occursin("*DEFINE_CURVE_TITLE", txt1)
    @test !occursin("*DEFINE_TABLE_2D", txt1)

    # Enable second visible curve -> *DEFINE_TABLE_2D with mm-ms-kg scaling & log strain rate
    d2.visible = true
    card2 = SS.ExportCardModalState(;
        title = "Steel_Multi",
        length_unit = "mm",
        time_unit = "ms",
        mass_unit = "kg",
        density = 7.85,
        mid = 20,
        cid_offset = 200,
        viscoplastic = false,
        log_strain_rate = true,
    )
    out2 = SS.export_material_card(st, card2; folder = tmpdir, density = 10)
    txt2 = read(out2, String)
    @test occursin("*DEFINE_TABLE_2D", txt2)
    @test occursin("7.85e-6", txt2)
    @test occursin("201", txt2) && occursin("202", txt2)
    # 100 /s * 1e-3 = 0.1 /ms -> ln(0.1) ≈ -2.3025851
    @test occursin("-2.302585", txt2)

    # Sync modulus across visible curves
    d3 = SS.CurveDataset(; id = 3, name = "Hidden", strain_rate = 10.0, is_true_stress = true,
                         visible = false, e_modulus = 70_000.0, is_fixed_modulus = true,
                         raw_strain = ep .+ s1 ./ 70_000.0, raw_stress = s1)
    push!(st.datasets, d3)
    st.active_dataset_idx = 1
    st.sync_modulus = true
    d1.e_modulus = 210_000.0
    d1.is_fixed_modulus = true
    d1.dirty_hardening_portion = true
    SS.update_dirty!(st)
    @test d2.e_modulus == 210_000.0
    @test d2.is_fixed_modulus == true
    @test d3.e_modulus == 70_000.0 # hidden curve untouched

    @test SS.solver_file_filter("LS-DYNA") == "k"
    custom_path = joinpath(tmpdir, "custom_card_name.k")
    out_custom = SS.export_material_card(st, card1; outpath = custom_path, density = 10)
    @test out_custom == custom_path
    @test isfile(custom_path)

    # LS-DYNA MAT_089: uses max E of active (visible) curves & reconstructed true stress-strain curves
    st.sync_modulus = false
    d1.e_modulus = 180_000.0
    d1.is_fixed_modulus = true
    d1.max_plastic_strain = 0.15
    d2.e_modulus = 220_000.0
    d2.is_fixed_modulus = true
    d2.max_plastic_strain = 0.25
    d3.e_modulus = 300_000.0 # hidden, should be ignored
    SS.update_dirty!(st)

    # Verify MAT_024 shared x-grid up to min(max_plastic_strain) = 0.15
    out24_shared = SS.export_material_card(st, card2; folder = tmpdir, density = 6)
    txt24_shared = read(out24_shared, String)
    @test occursin("                0.15", txt24_shared)
    @test !occursin("                0.25", txt24_shared)

    card89 = SS.ExportCardModalState(;
        solver = "LS-DYNA",
        model = "MAT_089",
        title = "Polymer_Test",
        length_unit = "mm",
        time_unit = "ms",
        mass_unit = "kg",
        density = 1.2,
        mid = 89,
        cid_offset = 300,
        viscoplastic = true,
    )
    out89 = SS.export_material_card(st, card89; folder = tmpdir, density = 10)
    txt89 = read(out89, String)
    @test occursin("*MAT_PLASTICITY_POLYMER_TITLE", txt89)
    @test occursin("Polymer_Test", txt89)
    @test occursin("    1.2e-6", txt89)
    # max E among visible (220_000 MPa) * 1e-3 (mm-ms-kg) = 220.0
    @test occursin("     220.0", txt89)
    @test occursin("*DEFINE_TABLE_2D", txt89)
    @test occursin("301", txt89) && occursin("302", txt89)
    # Verify LCSS is in Card 2 field 3 (columns 21:30) for MAT_089 (both vp=true and vp=false)
    lines89 = split(txt89, '\n')
    lcss_hdr_idx = findfirst(l -> occursin("lcss", l), lines89)
    @test lcss_hdr_idx !== nothing
    @test strip(lines89[lcss_hdr_idx + 1][21:30]) == "300"
    card89_novp = SS.ExportCardModalState(;
        solver = "LS-DYNA",
        model = "MAT_089",
        title = "Polymer_NoVP",
        density = 1.2,
        mid = 89,
        cid_offset = 350,
        viscoplastic = false,
    )
    txt89_novp = read(SS.export_material_card(st, card89_novp; folder = tmpdir, density = 10), String)
    lines89_novp = split(txt89_novp, '\n')
    lcss_hdr_novp = findfirst(l -> occursin("lcss", l), lines89_novp)
    @test lcss_hdr_novp !== nothing
    @test strip(lines89_novp[lcss_hdr_novp + 1][21:30]) == "350"
    # Verify LCSS is in Card 2 field 3 (columns 21:30) for MAT_024
    lines24 = split(txt2, '\n')
    lcss_hdr_24 = findfirst(l -> occursin("lcss", l), lines24)
    @test lcss_hdr_24 !== nothing
    @test strip(lines24[lcss_hdr_24 + 1][21:30]) == "200"
    # Both curves in MAT_089 should end at the same overlapping true strain
    et_end1 = d1.max_plastic_strain + Float64(d1.hardening_fitter(d1.max_plastic_strain)) / d1.e_modulus
    @test count(string(round(et_end1; sigdigits = 8)), txt89) == 2

    # Radioss / OpenCourant LAW36
    @test SS.solver_file_filter("Radioss / OpenCourant") == "rad"
    card36 = SS.ExportCardModalState(;
        solver = "Radioss / OpenCourant",
        model = "LAW36",
        title = "Steel_Law36",
        length_unit = "mm",
        time_unit = "ms",
        mass_unit = "kg",
        density = 7.85,
        mid = 36,
        cid_offset = 400,
        viscoplastic = true,
    )
    out36 = SS.export_material_card(st, card36; folder = tmpdir, density = 6)
    txt36 = read(out36, String)
    @test occursin("/MAT/LAW36/36", txt36)
    @test occursin("Steel_Law36", txt36)
    @test occursin("7.85e-6", txt36)
    @test occursin("/FUNCT/400", txt36) && occursin("/FUNCT/401", txt36)
    @test occursin("/END", txt36)

    # ANSYS APDL MISO (hardening & true stress mode)
    @test SS.solver_file_filter("ANSYS APDL") == "inp"
    card_apdl = SS.ExportCardModalState(;
        solver = "ANSYS APDL",
        model = "MISO",
        title = "Steel_MISO",
        length_unit = "mm",
        time_unit = "ms",
        mass_unit = "kg",
        density = 7.85,
        mid = 55,
        use_true_stress = true,
    )
    out_apdl = SS.export_material_card(st, card_apdl; folder = tmpdir, density = 6)
    txt_apdl = read(out_apdl, String)
    @test occursin("MP,EX,55,220.0", txt_apdl) # max E among visible curves
    @test occursin("MP,DENS,55,7.85e-6", txt_apdl)
    @test occursin("TB,MISO,55,1,6", txt_apdl)
    @test occursin("TB,RATE,55,1,2", txt_apdl)

    # ANSYS Engineering Data XML (single curve export, selectable when multiple active, mm/sec/MPa + kg/m^3)
    @test SS.solver_file_filter("ANSYS Engineering Data") == "xml"
    card_xml_default = SS.ExportCardModalState(;
        solver = "ANSYS Engineering Data",
        model = "XML",
        title = "Steel & Alloy <1>",
        density = 7.85,
        poisson = 0.31,
        selected_curve_id = d1.id,
    )
    out_xml_1 = SS.export_material_card(st, card_xml_default; folder = tmpdir, density = 5)
    @test endswith(out_xml_1, ".xml")
    txt_xml_1 = read(out_xml_1, String)
    @test occursin("<EngineeringData", txt_xml_1)
    @test occursin("<MatML_Doc>", txt_xml_1)
    @test occursin("<Name>Steel &amp; Alloy &lt;1&gt;</Name>", txt_xml_1)
    @test occursin("<Data>7850.0</Data>", txt_xml_1)
    @test occursin("<Units name=\"kg m^-3\">", txt_xml_1)
    @test occursin("<Units name=\"MPa\">", txt_xml_1)
    @test occursin("<Units name=\"mm mm^-1\">", txt_xml_1)
    @test occursin("<Data>$(round(d1.e_modulus; sigdigits = 8))</Data>", txt_xml_1)
    @test occursin("<Data>0.31</Data>", txt_xml_1)
    @test occursin("<Name>Multilinear Isotropic Hardening</Name>", txt_xml_1)
    @test occursin("(QS, sr=$(d1.strain_rate)/s)", txt_xml_1)

    # Select second curve when multiple curves are active
    card_xml_2 = SS.ExportCardModalState(;
        solver = "ANSYS Engineering Data",
        model = "XML",
        title = "Steel_HR",
        density = 7.85,
        selected_curve_id = d2.id,
    )
    out_xml_2 = SS.export_material_card(st, card_xml_2; folder = tmpdir, density = 5)
    txt_xml_2 = read(out_xml_2, String)
    @test occursin("<Data>$(round(d2.e_modulus; sigdigits = 8))</Data>", txt_xml_2)
    @test occursin("(HR, sr=$(d2.strain_rate)/s)", txt_xml_2)
    @test !occursin("(QS,", txt_xml_2)

    # PAM-CRASH MAT103
    @test SS.solver_file_filter("PAM-CRASH") == "pc"
    card_pc = SS.ExportCardModalState(;
        solver = "PAM-CRASH",
        model = "MAT103",
        title = "Steel_PC103",
        length_unit = "mm",
        time_unit = "ms",
        mass_unit = "kg",
        density = 7.85,
        mid = 103,
        cid_offset = 500,
    )
    out_pc = SS.export_material_card(st, card_pc; folder = tmpdir, density = 6)
    txt_pc = read(out_pc, String)
    @test occursin("MATER / 103 / 103", txt_pc)
    @test occursin("Steel_PC103", txt_pc)
    @test occursin("7.85e-6", txt_pc)
    @test occursin("FUNCT / 500", txt_pc) && occursin("FUNCT / 501", txt_pc)
    @test occursin("END", txt_pc)

    # Abaqus *PLASTIC + *ELASTIC + *RATE DEPENDENT
    @test SS.solver_file_filter("Abaqus") == "inp"
    card_abq = SS.ExportCardModalState(;
        solver = "Abaqus",
        model = "PLASTIC",
        title = "Steel_Abq",
        length_unit = "mm",
        time_unit = "ms",
        mass_unit = "kg",
        density = 7.85,
    )
    out_abq = SS.export_material_card(st, card_abq; folder = tmpdir, density = 6)
    txt_abq = read(out_abq, String)
    @test occursin("*MATERIAL, NAME=Steel_Abq", txt_abq)
    @test occursin("*DENSITY", txt_abq) && occursin("7.85e-6", txt_abq)
    @test occursin("*ELASTIC", txt_abq)
    @test occursin("*PLASTIC", txt_abq)
    @test occursin("*RATE DEPENDENT, TYPE=YIELD RATIO", txt_abq)

    # Nastran / OptiStruct MATS1 (exports lowest strain-rate curve)
    @test SS.solver_file_filter("Nastran / OptiStruct") == "fem"
    card_nas = SS.ExportCardModalState(;
        solver = "Nastran / OptiStruct",
        model = "MATS1",
        title = "Steel_MATS1",
        length_unit = "mm",
        time_unit = "ms",
        mass_unit = "kg",
        density = 7.85,
        mid = 77,
        cid_offset = 600,
    )
    out_nas = SS.export_material_card(st, card_nas; folder = tmpdir, density = 6)
    txt_nas = read(out_nas, String)
    @test occursin("lowest sr=0.001/s", txt_nas)
    @test occursin("MAT1,77,180.0,,0.3,7.85e-6", txt_nas)
    @test occursin("MATS1,77,600,PLASTIC,,1,1,", txt_nas)
    @test occursin("TABLES1,600", txt_nas)
    @test occursin("+,ENDT", txt_nas)

    # Solver "None" text exports (common X file vs separate files per curve)
    @test SS.solver_file_filter("None", "Tab Delimited") == "tsv"
    card_txt_common = SS.ExportCardModalState(;
        solver = "None",
        model = "Semicolon Delimited",
        length_unit = "mm",
        time_unit = "ms",
        mass_unit = "kg",
        common_x_axis = true,
        export_hardening = true,
        export_true_stress_fit = true,
    )
    base_out = joinpath(tmpdir, "my_curves.csv")
    SS.export_material_card(st, card_txt_common; outpath = base_out, density = 6)
    @test isfile(joinpath(tmpdir, "my_curves_hardening.csv"))
    @test isfile(joinpath(tmpdir, "my_curves_true_stress.csv"))
    @test occursin(";", read(joinpath(tmpdir, "my_curves_hardening.csv"), String))

    # Separate files per curve (unrestricted X)
    sep_dir = joinpath(tmpdir, "sep")
    card_txt_sep = SS.ExportCardModalState(;
        solver = "None",
        model = "Tab Delimited",
        common_x_axis = false,
        export_hardening = true,
        export_true_stress_fit = true,
    )
    SS.export_material_card(st, card_txt_sep; folder = sep_dir, density = 6)
    @test isfile(joinpath(sep_dir, "QS_hardening.tsv"))
    @test isfile(joinpath(sep_dir, "HR_hardening.tsv"))
    @test isfile(joinpath(sep_dir, "QS_true_stress.tsv"))
    @test isfile(joinpath(sep_dir, "HR_true_stress.tsv"))
    # HR curve should reach its own max_plastic_strain (0.25), not restricted to QS (0.15)
    @test occursin("0.25", read(joinpath(sep_dir, "HR_hardening.tsv"), String))

    # Julia app entrypoint (`ssfit`)
    @test isdefined(SS, :main)
    @test SS.main(["--help"]) == 0
    st_app = SS.launch_gui(; precompile_run = true, initial_files = ["dummy_a.csv"])
    @test st_app.dropped_files == ["dummy_a.csv"]
end

@testset "Non-Parametric Extrapolation Non-Crossing" begin
    # Construct 3 spline curves where lower-rate curves have steeper end_slope that would cross higher-rate curves
    xk = collect(LinRange(0.0, 0.2, 5))
    yk_hi = [200.0, 240.0, 260.0, 270.0, 275.0]
    yk_mid = [180.0, 215.0, 235.0, 250.0, 268.0]
    yk_lo = [160.0, 195.0, 215.0, 235.0, 260.0]

    f_hi = SS.FittedSplineHardening(PCHIPInterpolation, PCHIPInterpolation(yk_hi, xk), xk, yk_hi)
    f_mid = SS.FittedSplineHardening(PCHIPInterpolation, PCHIPInterpolation(yk_mid, xk), xk, yk_mid)
    f_lo = SS.FittedSplineHardening(PCHIPInterpolation, PCHIPInterpolation(yk_lo, xk), xk, yk_lo)

    results = Any[f_lo, f_mid, f_hi]
    rates = [0.01, 1.0, 100.0]
    emax = 0.6
    # Before adjustment, extrapolation up to 0.6 crosses
    ok_before, _, _ = SS.check_rate_ordering(results, rates, collect(LinRange(0.0, emax, 100)))
    @test !ok_before

    SS._adjust_noncrossing_downward!(results, [1, 2, 3], rates, emax, 1e-3, true)
    ok_after, _, _ = SS.check_rate_ordering(results, rates, collect(LinRange(0.0, emax, 100)))
    @test ok_after
end

@testset "Analytical Parameter Editing & Physical Limits" begin
    @test length(SS.hardening_param_specs(SS.Bilinear)) == 2
    @test length(SS.hardening_param_specs(SS.Swift)) == 3
    @test length(SS.hardening_param_specs(SS.Voce)) == 3
    @test length(SS.hardening_param_specs(SS.HockettSherby)) == 4
    @test length(SS.hardening_param_specs(SS.StoughtonYoon)) == 5
    @test length(SS.hardening_param_specs(SS.SwiftVoce)) == 8
    @test isempty(SS.hardening_param_specs(LinearInterpolation))
    @test isempty(SS.hardening_param_specs(SS.ISpline))

    for law in SS.PARAMETRIC_HARDENING_LAWS
        for spec in SS.hardening_param_specs(law)
            @test spec.lb >= 0.0
            @test spec.ub >= spec.lb
        end
    end

    ep = collect(LinRange(0.0, 0.2, 40))
    sig = @. 500.0 * (0.01 + ep)^0.2
    ds = SS.CurveDataset(; id = 1, name = "SwiftTest", is_true_stress = true,
                         raw_strain = ep .+ sig ./ 200_000.0, raw_stress = sig,
                         hardening_interpolant = SS.Swift)
    st = SS.AppState(; datasets = [ds])
    SS.update_dirty!(st)

    @test ds.hardening_fitter isa SS.FittedHardeningCurve
    @test length(ds.hardening_fitter.pmin) == 3

    # Manual parameter edit updates curve and status without triggering re-fit
    @test SS.set_hardening_param!(ds, 1, 600.0)
    @test ds.hardening_fitter.pmin[1] == 600.0
    @test !ds.dirty_fit
    @test occursin("600", ds.fit_status_text)
    val_at_01 = ds.hardening_fitter(0.1)
    SS.update_dirty!(st)
    @test ds.hardening_fitter.pmin[1] == 600.0
    @test ds.hardening_fitter(0.1) ≈ val_at_01

    # Negative value is clamped to physical lower bound (>= 0)
    @test SS.set_hardening_param!(ds, 3, -0.5)
    @test ds.hardening_fitter.pmin[3] == 0.0
    @test !SS.set_hardening_param!(ds, 3, NaN)
    @test ds.hardening_fitter.pmin[3] == 0.0

    # Switching to non-parametric law makes set_hardening_param! a no-op
    ds.hardening_interpolant = LinearInterpolation
    ds.dirty_fit = true
    SS.update_dirty!(st)
    @test !SS.set_hardening_param!(ds, 1, 100.0)
end

@testset "Curve Family Styling & Accent Derivation" begin
    accent = SS.CURVE_PALETTE[1] # Blue

    # Identity derivation preserves RGB
    c_id = SS.derive_accent_color(accent)
    @test c_id.x ≈ accent[1] atol=1e-5
    @test c_id.y ≈ accent[2] atol=1e-5
    @test c_id.z ≈ accent[3] atol=1e-5
    @test c_id.w ≈ accent[4] atol=1e-5

    # Lighter and darker shifts move luminance in the expected direction
    c_light = SS.derive_accent_color(accent; lightness_shift = 0.2)
    c_dark = SS.derive_accent_color(accent; lightness_shift = -0.2)
    @test (c_light.x + c_light.y + c_light.z) > (c_id.x + c_id.y + c_id.z)
    @test (c_dark.x + c_dark.y + c_dark.z) < (c_id.x + c_id.y + c_id.z)

    # Small hue shift changes RGB while keeping all channels valid in [0, 1]
    c_hue = SS.derive_accent_color(accent; hue_shift = 15.0)
    @test (c_hue.x != c_id.x || c_hue.y != c_id.y || c_hue.z != c_id.z)
    @test 0.0f0 <= c_hue.x <= 1.0f0 && 0.0f0 <= c_hue.y <= 1.0f0 && 0.0f0 <= c_hue.z <= 1.0f0

    # All curve subtypes are registered and produce distinct colors/styles
    subtypes = (:raw, :engineering, :true_stress, :hardening_points,
                :hardening_fit, :true_stress_fit, :modulus_line, :offset_line)
    for sub in subtypes
        @test haskey(SS.CURVE_FAMILY_STYLES, sub)
        col = SS.curve_color(accent, sub)
        @test 0.0f0 <= col.x <= 1.0f0 && 0.0f0 <= col.y <= 1.0f0 && 0.0f0 <= col.z <= 1.0f0 && 0.0f0 <= col.w <= 1.0f0
    end
    @test SS.curve_color(accent, :hardening_fit) != SS.curve_color(accent, :true_stress_fit)
    @test SS.curve_color(accent, :raw) != SS.curve_color(accent, :true_stress)
end


        