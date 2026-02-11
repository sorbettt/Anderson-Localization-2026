using LinearAlgebra
using Random
using Plots
using LinearAlgebra
using MAT
using ImageFiltering

# using transfer matrix method:  https://andtherewaslight.github.io/multilayer/
# (See https://org-arl.github.io/UnderwaterAcoustics.jl/ for more complex models)

# global constants
μ = 0.0
ζ = 0.0
μ = 1.88e-3 # shear viscosity in Pas = Kg/(m sec)
ζ = 3.0e-3 # bulk viscosity in Pas


# measured staircase
function measured_layers()

    #data = matopen("itp1_station1.mat")
    #data = matopen("itp1_station1257.mat")
    #data = matopen("itp57_station43.mat")

    data = matopen("itp1_station1_compressibility.mat")
    #data = matopen("itp1_station1257_compressibility.mat")
    #data = matopen("itp57_station43_compressibility.mat")

    println(keys(data))
    depth = read(data, "depth")  
    speed = read(data, "c")
    temp = read(data, "temperature")
    ρ = read(data, "density_insitu")
    #pot_ρ = read(data, "density_potential")
    close(data)
    
    #display(depth)
    #display(speed)
    #display(ρ)

    Ndepth = length(depth)
    Nspeed = length(speed)
    if Ndepth != Nspeed 
        println("Warning: Depth and speed arrays have different lengths")
        exit()
    end
    N = Nspeed  #

    for i = 1:N # remove NaN entries by using previous speed 
        if isnan(speed[i])
            println("Warning: Speed is not a number. Replacing with previous speed.")
            speed[i] = speed[i-1]
        end
    end

    ker = ImageFiltering.Kernel.gaussian(20.0) 
    #speed = imfilter(speed, ker) # smooth the speed data
    #ρ = imfilter(ρ, ker) # smooth the density data

    c = zeros(Float64, N)
    d = zeros(Float64, N)
    for i in 1:N-1
        c[i] = speed[i]
        d[i] = depth[i] - depth[i+1]
        if d[i] <= 0.0 
            println("negative spacing")
            exit()
        end
    end
    c[N] = speed[N] 
    
    return (c, d, ρ)
end

# idealized thermohaline staircase
function staircase_layers(γ::Float64, δ::Float64)

    N = 100 # number of layers
    
    Random.seed!(123)
   
    c = zeros(Float64, N)
    d = zeros(Float64, N)
    ρ = 1.0e3 * ones(Float64, N)

    c[1] = 1.0
    for i in 1:N-1
        #d[i] = 1.0 + δ * (rand(Float64) - 0.5) # get new layer thickness
        d[i] = 1.0 + δ * randn(Float64)
        if d[i] <= 0.0
            d[i] = 0.0
        end
        c[i+1] = c[i] + γ * d[i] # staircase has steps in sound speed
    end

    return (c, d, ρ)
end

# random speeds to demonstrate localization
function random_layers(γ::Float64)

    N = 100 # number of layers

    Random.seed!(123)

    c = zeros(Float64, N)
    d = zeros(Float64, N)
    ρ = 1.0e3 * ones(Float64, N)
 
    c[1] = 1.0
    for i in 1:N-1
        d[i] = 1.0
        c[i+1] = c[1] + γ * randn(Float64) # random change in speed
    end

    return (c, d, ρ)
end

function periodic_layers(γ::Float64)

    N = 100 # number of layers

    c = zeros(Float64, N)
    d = zeros(Float64, N)
    ρ = 1.0e3 * ones(Float64, N)
 
    for i in 1:N
        d[i] = 1.0
        c[i] = 1.0 + γ * (-1)^i
    end

    return (c, d, ρ)
end

function uniform_layers(γ::Float64, δ::Float64)

    N = 100 # number of layers

    c = zeros(Float64, N)
    d = zeros(Float64, N)
    ρ = 1.0e3 * ones(Float64, N)

    c[1] = 1.0
    for i in 1:N-1
        d[i] = δ
        c[i+1] = c[i] + γ * d[i]
    end

    return (c, d, ρ)
end

function single_step()

    N = 100 # number of layers

    c = zeros(Float64, N)
    d = zeros(Float64, N)
    ρ = 1.0e3 * ones(Float64, N)

    for i in 1:N-1
        d[i] = 1.0
        if i < N/2
            c[i] = 1.0
        else
            c[i] = 2.0
        end
    end
    c[N] = 2.0

    return (c, d, ρ)
end

function two_steps()

    N = 100 # number of layers

    c = zeros(Float64, N)
    d = zeros(Float64, N)
    ρ = 1.0e3 * ones(Float64, N)

    for i in 1:N-1
        d[i] = 1.0
        if i <= N/4 || i >= 3*N/4
            c[i] = 1.0
        else i > N/4 && i < 3*N/4
            c[i] = 2.0
        end
    end
    c[N] = 1.0

    return (c, d, ρ)
end

function speed_profile(c::Array{Float64}, d::Array{Float64})

    N = length(d)
    z = zeros(Float64, 2*N)
    s = zeros(Float64, 2*N)
    s[1] = c[1]
    z[1] = sum(d)
    z[2] = z[1]
    for i in 1:N-1
        j = 2*i
        z[j+1] = z[j] - d[i] # depth
        z[j+2] = z[j+1] # repeat to make step
        s[j] = c[i]
        s[j+1] = c[i]
    end
    s[2*N] = c[N]
    
    return plot(z, s, xlabel = "depth (m)", ylabel = "speed (m/s)", legend = false, title = "Speed vs. Depth")

end

function density_profile(ρ::Array{Float64}, d::Array{Float64})

    N = length(d)
    z = zeros(Float64, 2*N)
    s = zeros(Float64, 2*N)
    s[1] = ρ[1]
    z[1] = sum(d)
    z[2] = z[1]
    for i in 1:N-1
        j = 2*i
        z[j+1] = z[j] - d[i] # depth
        z[j+2] = z[j+1] # repeat to make step
        s[j] = ρ[i]
        s[j+1] = ρ[i]
    end
    s[2*N] = ρ[N]
    
    return plot(z, s, xlabel = "depth (m)", ylabel = "density (kg/m^3)", legend = false, title = "Density vs. Depth")

end

# dispersion relation including dissipation due to Stokes law but not boric acid or MgSO4
# See https://en.wikipedia.org/wiki/Stokes%27s_law_of_sound_attenuation
function dispersion(ω::Float64, c::Float64, ρ::Float64) 

    v = (4.0*μ/3.0 + ζ)im
    return (ω/c) * sqrt(1.0 + ω*v/(ρ*c^2))

end

function group_velocity(ω::Float64, c::Float64, ρ::Float64) 

    v = (4.0*μ/3.0 + ζ)im
    k = dispersion(ω, c, ρ)
    return 2.0*c^2*k / (2.0*c^2*k^2/ω + ω^2*v/(ρ*c^2))

end

# Define the transfer matrix
function transfer_matrix(z1::Float64, z2::Float64)

    t = zeros(ComplexF64, 2, 2)
    c = z2/z1

    t[1, 1] = 0.5 * (1 + c)
    t[2, 2] = t[1, 1]
    t[1, 2] = 0.5 * (1 - c)
    t[2, 1] = t[1, 2]

    return t
end

# same thing but allows complex impedance (handy for oblique/evanescent cases)
function transfer_matrix(z1::ComplexF64, z2::ComplexF64)

    t = zeros(ComplexF64, 2, 2)
    c = z2/z1

    t[1, 1] = 0.5 * (1 + c)
    t[2, 2] = t[1, 1]
    t[1, 2] = 0.5 * (1 - c)
    t[2, 1] = t[1, 2]

    return t
end

function transfer_matrix_twomodes(z1::Float64, z2::Float64)

    t = transfer_matrix(z1, z2)
    zero = zeros(ComplexF64, 2, 2)

    return [t zero; zero t]
    
end

#define the propagation matrix
function propagator(k::ComplexF64, d::Float64; phase::Symbol=:coherent, rng::AbstractRNG=Random.default_rng())

    p = zeros(ComplexF64, 2, 2)

    if phase == :coherent
        p[1, 1] = exp(-1.0im*k*d)
        p[2, 2] = exp(1.0im*k*d) # N.B. NOT complex conjugate
        return p
    elseif phase == :scrambled
        # same attenuation, random phase -> kills interference cleanly
        mag_f = abs(exp(-1.0im*k*d))
        mag_b = abs(exp(1.0im*k*d))
        ϕ = 2π * rand(rng)
        p[1, 1] = mag_f * exp(-1.0im * ϕ)
        p[2, 2] = mag_b * exp(1.0im * ϕ)
        return p
    else
        error("unknown phase=$phase (use :coherent or :scrambled)")
    end

end

function propagator_twomodes(k::ComplexF64, d::Float64; phase::Symbol=:coherent, rng::AbstractRNG=Random.default_rng())

    p = propagator(k, d; phase=phase, rng=rng)
    zero = zeros(ComplexF64, 2, 2)

    return [p zero; zero p]
    
end

function rotate_twomodes(θ::Float64) # Faraday rotation into an imaginary mode

    id = Matrix{Float64}(I, 2, 2)

    return [cos(θ)*id [sin(θ) 0; 0 -sin(θ)]; [-sin(θ) 0; 0 sin(θ)] cos(θ)*id]

end

function total_transfer(ω::Float64, c::Array{Float64}, d::Array{Float64}, ρ::Array{Float64};
                        phase::Symbol=:coherent, rng::AbstractRNG=Random.default_rng())

    pt = Matrix{ComplexF64}(I, 2, 2)
    N = length(d)
    
    for i in 1:N-1
        z1 = ρ[i]*c[i]
        z2 = ρ[i+1]*c[i+1]
        k2 = dispersion(ω, c[i+1], ρ[i+1])
        pt = pt * transfer_matrix(z1, z2) * propagator(k2, d[i+1]; phase=phase, rng=rng) # add layers
    end

    return pt

end

function total_transfer(ω::Float64, θ::Float64, c::Array{Float64}, d::Array{Float64}, ρ::Array{Float64};
                        phase::Symbol=:coherent, rng::AbstractRNG=Random.default_rng())

    pt = Matrix{ComplexF64}(I, 4, 4)
    N = length(d)

    for i in 1:N-1
        z1 = ρ[i]*c[i]
        z2 = ρ[i+1]*c[i+1]
        k2 = dispersion(ω, c[i+1], ρ[i+1])
        pt = pt * transfer_matrix_twomodes(z1, z2) * propagator_twomodes(k2, d[i+1]; phase=phase, rng=rng) * rotate_twomodes(θ*d[i+1])
    end

    return pt
    
end

# angle-dependent single-mode model ("multi-mode" = sweep over θ0)
# idea: keep Snell p = sin(θ0)/c0 fixed across layers

cosθ_from_p(c::Float64, p::Float64) = sqrt(complex(1.0 - (p*c)^2))
Z_oblique(ρ::Float64, c::Float64, p::Float64) = (ρ*c) / cosθ_from_p(c, p)
kz_oblique(ω::Float64, c::Float64, ρ::Float64, p::Float64) = dispersion(ω, c, ρ) * cosθ_from_p(c, p)

function total_transfer_oblique(ω::Float64, p::Float64, c::Vector{Float64}, d::Vector{Float64}, ρ::Vector{Float64};
                                phase::Symbol=:coherent, rng::AbstractRNG=Random.default_rng())
    pt = Matrix{ComplexF64}(I, 2, 2)
    N = length(d)

    for i in 1:N-1
        Z1 = Z_oblique(ρ[i], c[i], p)
        Z2 = Z_oblique(ρ[i+1], c[i+1], p)
        kz2 = kz_oblique(ω, c[i+1], ρ[i+1], p)
        pt = pt * transfer_matrix(ComplexF64(Z1), ComplexF64(Z2)) * propagator(kz2, d[i+1]; phase=phase, rng=rng)
    end

    return pt
end

# wrapper: allows ρ to come in as Nx1 Matrix from MAT files
function total_transfer_oblique(ω::Float64, p::Float64, c::Vector{Float64}, d::Vector{Float64}, ρ::AbstractArray{Float64};
                                phase::Symbol=:coherent, rng::AbstractRNG=Random.default_rng())
    return total_transfer_oblique(ω, p, c, d, vec(ρ); phase=phase, rng=rng)
end

function rt_oblique(ω::Float64, θ0_deg::Float64, c::Vector{Float64}, d::Vector{Float64}, ρ::Vector{Float64};
                    phase::Symbol=:coherent, rng::AbstractRNG=Random.default_rng())
    N = length(d)
    p = sin(deg2rad(θ0_deg)) / c[1]

    # quick flux-ish factor: group velocity times cosθ
    s1 = group_velocity(ω, c[1], ρ[1]) * cosθ_from_p(c[1], p)
    sN = group_velocity(ω, c[N], ρ[N]) * cosθ_from_p(c[N], p)

    pt = total_transfer_oblique(ω, p, c, d, ρ; phase=phase, rng=rng)
    r_amp = pt[2, 1] / pt[1, 1]
    t_amp = 1.0 / pt[1, 1]

    R = abs(r_amp)^2
    T = real(sN)/real(s1) * abs(t_amp)^2
    return (R=R, T=T, loss=1.0 - (R + T))
end

function rt_oblique(ω::Float64, θ0_deg::Float64, c::Vector{Float64}, d::Vector{Float64}, ρ::AbstractArray{Float64};
                    phase::Symbol=:coherent, rng::AbstractRNG=Random.default_rng())
    return rt_oblique(ω, θ0_deg, c, d, vec(ρ); phase=phase, rng=rng)
end

function angle_sweep(ω::Float64, c::Vector{Float64}, d::Vector{Float64}, ρ::Vector{Float64};
                     θmax_deg::Float64=70.0, nθ::Int=200, phase::Symbol=:coherent, seed::Int=123)
    rng = MersenneTwister(seed)

    θs = collect(range(0.0, θmax_deg, length=nθ))
    Rvals = zeros(Float64, nθ)
    Tvals = zeros(Float64, nθ)

    for i in 1:nθ
        rt = rt_oblique(ω, θs[i], c, d, ρ; phase=phase, rng=rng)
        Rvals[i] = rt.R
        Tvals[i] = rt.T
    end

    pR = plot(θs, Rvals, xlabel="θ0 (deg)", ylabel="R", legend=false,
              title="R vs angle ($(phase))")
    pT = plot(θs, Tvals, xlabel="θ0 (deg)", ylabel="T", legend=false,
              title="T vs angle ($(phase))")
    return plot(pR, pT, layout=(1,2), size=(1100,400))
end

function angle_sweep(ω::Float64, c::Vector{Float64}, d::Vector{Float64}, ρ::AbstractArray{Float64};
                     θmax_deg::Float64=70.0, nθ::Int=200, phase::Symbol=:coherent, seed::Int=123)
    return angle_sweep(ω, c, d, vec(ρ); θmax_deg=θmax_deg, nθ=nθ, phase=phase, seed=seed)
end

function wl_angle_diagnostic(ω::Float64, θ0_deg::Float64, c::Vector{Float64}, d::Vector{Float64}, ρ::Vector{Float64};
                             nsamples::Int=200, jitter::Float64=0.02, seed::Int=1234)
    rng = MersenneTwister(seed)
    Rc = 0.0; Rs = 0.0

    for _ in 1:nsamples
        dtmp = copy(d)
        for j in 1:length(dtmp)-1
            dtmp[j] = max(1e-6, dtmp[j] * (1.0 + jitter * randn(rng)))
        end

        coh = rt_oblique(ω, θ0_deg, c, dtmp, ρ; phase=:coherent, rng=rng)
        scr = rt_oblique(ω, θ0_deg, c, dtmp, ρ; phase=:scrambled, rng=rng)
        Rc += coh.R
        Rs += scr.R
    end

    Rc /= nsamples
    Rs /= nsamples
    println("WL-ish check @ ω=$ω, θ0=$(θ0_deg)°")
    println("  <R> coh = $Rc")
    println("  <R> scr = $Rs")
    println("  ΔR = $(Rc - Rs)  (interference contribution)")
end

function wl_angle_diagnostic(ω::Float64, θ0_deg::Float64, c::Vector{Float64}, d::Vector{Float64}, ρ::AbstractArray{Float64};
                             nsamples::Int=200, jitter::Float64=0.02, seed::Int=1234)
    return wl_angle_diagnostic(ω, θ0_deg, c, d, vec(ρ); nsamples=nsamples, jitter=jitter, seed=seed)
end

function sanity_check()

    N = 100
    ω = 2.0 # angular frequency of wave
    γ = 1.1 # background velocity gradient
    θ = 0.1 # Faraday rotation into imagined mode
    δ = 0.5

    c, d, ρ = staircase_layers(γ, δ)
    #c, d = two_steps()

    s1 = group_velocity(ω, c[1], ρ[1])
    sN = group_velocity(ω, c[N], ρ[N])

    #pt = total_transfer(ω, c, d, ρ)
    #r = abs(pt[2, 1]/pt[1, 1])^2 # reflectance
    #t = real(sN)/real(s1) * abs(1.0/pt[1, 1])^2 # transmission

    pt = total_transfer(ω, θ, c, d, ρ)
    den = abs(pt[1,3]*pt[3,1]-pt[1,1]*pt[3,3])^2
    r = (abs(pt[2,3]*pt[3,1]-pt[2,1]*pt[3,3])^2 + abs(pt[3,3]*pt[4,1]-pt[3,1]*pt[4,3])^2)/den
    t = real(sN)/real(s1) * (abs(pt[3,3])^2 + abs(pt[3,1])^2)/den 

    println("Reflectance = ", r)
    println("Transmission = ", t)
    println("Loss (sanity check) = ", 1.0 - t - r)
    println("Trace of transfer matrix = ", tr(pt))
    println("\n")

end

function frequency_scan(c::Array{Float64}, d::Array{Float64}, ρ::Array{Float64}, θ::Float64) #2 modes

    plot_points = 1000
    ω = zeros(Float64, plot_points)
    reflect = zeros(Float64, plot_points)
    transmit = zeros(Float64, plot_points)
    lost = zeros(Float64, plot_points)
    localization_length = zeros(Float64, plot_points)

    ω0 = 100.0 # 100 for measured layers, 1.0 for synthetic ones
    Δω = 1.0 # 1.0 for measured layers, 0.01 for synthetic ones

    N = length(d)

    for i in 1:plot_points

        ω[i] = Δω * i + ω0

        s1 = group_velocity(ω[i], c[1], ρ[1])
        sN = group_velocity(ω[i], c[N], ρ[N])

        if θ == 0.0 # single mode 

            pt = total_transfer(ω[i], c, d, ρ) 
            reflect[i] = abs(pt[2, 1])^2/abs(pt[1, 1])^2 
            transmit[i] = real(sN)/real(s1) * abs(1.0/pt[1, 1])^2
            lost[i] = 1.0 - (transmit[i] + reflect[i])

        else # two modes

            pt = total_transfer(ω[i], θ, c, d, ρ) 
            den = abs(pt[1,3]*pt[3,1]-pt[1,1]*pt[3,3])^2
            reflect[i] = (abs(pt[2,3]*pt[3,1]-pt[2,1]*pt[3,3])^2 + abs(pt[3,3]*pt[4,1]-pt[3,1]*pt[4,3])^2)/den
            #reflect[i] = abs(pt[2,3]*pt[3,1]-pt[2,1]*pt[3,3])^2/den # only mode 1
            transmit[i] = real(sN)/real(s1) * (abs(pt[3,3])^2 + abs(pt[3,1])^2)/den 
            lost[i] = 1.0 - (transmit[i] + reflect[i])

        end

        lyapunov = (0.5/N) * log(maximum(eigvals(pt * adjoint(pt))))
        localization_length[i] = abs(1.0/lyapunov)

    end

    #display(localization_length)

    reflectance = plot(ω, reflect, xlabel = "ω (radians/sec)", ylabel = "reflectance", 
        legend = false, title = "Reflectance vs. Frequency")

    transmittance = plot(ω, transmit, xlabel = "ω (radians/sec)", ylabel = "transmittance", 
        legend = false, title = "Transmittance vs. Frequency")

    loss = plot(ω, lost, xlabel = "ω (radians/sec)", ylabel = "loss", 
        legend = false, title = "loss vs. Frequency")

    localization = plot(ω, localization_length, xlabel = "ω (radians/sec)", ylabel = "length", 
        legend = false, title = "Localization Length", ylims = (0, N))

    return reflectance
    
end

#Weak-localization diagnostics (coherent vs scrambled)

function _truncate_stack(c::Vector{Float64}, d::Vector{Float64}, ρ::Vector{Float64}, n::Int)
    n < 2 && error("need n>=2 layers")
    n > length(c) && error("n exceeds stack length")
    c2 = c[1:n]
    d2 = d[1:n]
    ρ2 = ρ[1:n]
    d2[1] = 0.0
    d2[end] = 0.0
    return (c2, d2, ρ2)
end

function wl_reflection_sweep(ωs::AbstractVector{<:Real}, θ0_deg::Float64,
                             c::Vector{Float64}, d::Vector{Float64}, ρ::Vector{Float64};
                             nsamples::Int=200, jitter::Float64=0.02, seed::Int=1234)
    rng = MersenneTwister(seed)
    Rcoh = zeros(Float64, length(ωs))
    Rscr = zeros(Float64, length(ωs))

    for s in 1:nsamples
        dtmp = copy(d)
        for j in 1:length(dtmp)-1
            dtmp[j] = max(1e-6, dtmp[j] * (1.0 + jitter * randn(rng)))
        end

        for (i, ω) in pairs(ωs)
            coh = rt_oblique(Float64(ω), θ0_deg, c, dtmp, ρ; phase=:coherent, rng=rng)
            scr = rt_oblique(Float64(ω), θ0_deg, c, dtmp, ρ; phase=:scrambled, rng=rng)
            Rcoh[i] += coh.R
            Rscr[i] += scr.R
        end
    end

    Rcoh ./= nsamples
    Rscr ./= nsamples
    return (Rcoh=Rcoh, Rscr=Rscr, ΔR=Rcoh .- Rscr)
end

function wl_thickness_scaling(ω::Float64, θ0_deg::Float64,
                              c::Vector{Float64}, d::Vector{Float64}, ρ::Vector{Float64};
                              fracs::AbstractVector{<:Real}=collect(range(0.1, 1.0, length=10)),
                              nsamples::Int=200, jitter::Float64=0.02, seed::Int=1234)
    rng = MersenneTwister(seed)
    N = length(c)
    ns = [max(2, min(N, Int(round(f * N)))) for f in fracs]

    Rcoh = zeros(Float64, length(ns))
    Rscr = zeros(Float64, length(ns))

    for (k, n) in pairs(ns)
        cN, dN, ρN = _truncate_stack(c, d, ρ, n)
        Rc = 0.0
        Rs = 0.0

        for _ in 1:nsamples
            dtmp = copy(dN)
            for j in 1:length(dtmp)-1
                dtmp[j] = max(1e-6, dtmp[j] * (1.0 + jitter * randn(rng)))
            end
            coh = rt_oblique(ω, θ0_deg, cN, dtmp, ρN; phase=:coherent, rng=rng)
            scr = rt_oblique(ω, θ0_deg, cN, dtmp, ρN; phase=:scrambled, rng=rng)
            Rc += coh.R
            Rs += scr.R
        end

        Rcoh[k] = Rc / nsamples
        Rscr[k] = Rs / nsamples
    end

    return (ns=ns, Rcoh=Rcoh, Rscr=Rscr, ΔR=Rcoh .- Rscr)
end


sanity_check()

c, d, ρ = measured_layers()

γ = 0.1 # background velocity gradient
δ = 0.8 # fluctuation in step size

#c, d, ρ = staircase_layers(γ, δ)
#c, d, ρ = uniform_layers(γ, δ)
#c, d, ρ = random_layers(γ)
#c, d, ρ = periodic_layers(γ)
#c, d, ρ = single_step()
#c, d, ρ = two_steps()

println("Number of layers = ", length(d))

θ = 0.0 # Faraday rotation angle

plot(speed_profile(c, d),
             density_profile(ρ, d),
             frequency_scan(c, d, ρ, θ),
             layout=(2, 2), size=(1200, 900))

# Saving guarantees you can view the output.
savefig("multilayer_output.png")
println("Saved plot to multilayer_output.png")

# quick angle stuff (saved. can compare)
ω_test = 200.0
savefig(angle_sweep(ω_test, c, d, vec(ρ); phase=:coherent), "angle_sweep_coherent.png")
savefig(angle_sweep(ω_test, c, d, vec(ρ); phase=:scrambled), "angle_sweep_scrambled.png")
println("Saved angle sweeps to angle_sweep_coherent.png and angle_sweep_scrambled.png")

# this prints ΔR (coh - scrambled). if it's not ~0, interference matters.
wl_angle_diagnostic(ω_test, 30.0, c, d, vec(ρ); nsamples=200, jitter=0.02)

# ω-sweep: coherent vs scrambled (ensemble averaged)
ωs = collect(range(50.0, 500.0, length=250))
θ0_demo = 30.0
wl = wl_reflection_sweep(ωs, θ0_demo, c, d, vec(ρ); nsamples=200, jitter=0.02, seed=1234)
pwl = plot(ωs, wl.Rcoh, label="<R> coherent", xlabel="ω (rad/s)", ylabel="<R>")
plot!(pwl, ωs, wl.Rscr, label="<R> scrambled")
savefig(pwl, "wl_reflection_sweep.png")
println("Saved WL ω-sweep to wl_reflection_sweep.png")

# thickness scaling: does ΔR grow with N?
ts = wl_thickness_scaling(ω_test, θ0_demo, c, d, vec(ρ); nsamples=200, jitter=0.02, seed=1234)
println("Thickness scaling @ ω=$ω_test, θ0=$(θ0_demo)° (showing n, <R>coh, <R>scr, ΔR)")
for i in 1:length(ts.ns)
    println("  n=$(ts.ns[i])  Rc=$(ts.Rcoh[i])  Rs=$(ts.Rscr[i])  ΔR=$(ts.ΔR[i])")
end
pts = plot(ts.ns, ts.ΔR, marker=:circle, xlabel="n layers", ylabel="ΔR = <R>coh - <R>scr",
           legend=false, title="Interference correction vs thickness")
savefig(pts, "wl_thickness_scaling.png")
println("Saved thickness scaling to wl_thickness_scaling.png")

