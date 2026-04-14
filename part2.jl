####### CODE REPRIS DE uc_model.jl ########################


# Tested with Julia v1.1, JSON v0.21, JuMP v0.19, Cbc v0.6

using JSON
using JuMP
using StatsPlots
using Plots


println("loading data")

## Grab instance file from first command line argument
data_file = ARGS[1]
data = JSON.parsefile(data_file)


println("model building")

thermal_gens = keys(data["thermal_generators"])
renewable_gens = keys(data["renewable_generators"])
time_periods = 1:data["time_periods"]

gen_startup_categories = Dict(g => 1:length(gen["startup"]) for (g,gen) in data["thermal_generators"])
gen_pwl_points = Dict(g => 1:length(gen["piecewise_production"]) for (g,gen) in data["thermal_generators"])

m = Model()

@variable(m, cg[thermal_gens,time_periods])
@variable(m, pg[thermal_gens,time_periods] >= 0)
@variable(m, pw[renewable_gens,time_periods] >= 0)
@variable(m, rg[thermal_gens,time_periods] >= 0)
@variable(m, ug[thermal_gens,time_periods], binary=true)
@variable(m, vg[thermal_gens,time_periods], binary=true)
@variable(m, wg[thermal_gens,time_periods], binary=true)
@variable(m, delta_sg[g in thermal_gens,gen_startup_categories[g],time_periods], binary=true)
@variable(m, 0 <= lambda_lg[g in thermal_gens,gen_pwl_points[g],time_periods] <= 1)


@objective(m, Min,
    sum(
        sum(
            cg[g,t] + gen["piecewise_production"][1]["cost"]*ug[g,t] +
            sum(
                gen_startup["cost"]*delta_sg[g,i,t]
            for (i, gen_startup) in enumerate(gen["startup"]))
        for t in time_periods)
    for (g, gen) in data["thermal_generators"])
) # (1)

for (g, gen) in data["thermal_generators"]

    if gen["unit_on_t0"] == 1
        @constraint(m, sum( (ug[g,t]-1) for t in 1:min(data["time_periods"], gen["time_up_minimum"] - gen["time_up_t0"]) ) == 0) # (4)
    else
        @constraint(m, sum( ug[g,t] for t in 1:min(data["time_periods"], gen["time_down_minimum"] - gen["time_down_t0"]) ) == 0) # (5)
    end

    @constraint(m, ug[g,1] - gen["unit_on_t0"] == vg[g,1] - wg[g,1]) # (6)

    @constraint(m, 0 ==
        sum(
            sum(
                delta_sg[g,i,t]
            for t in max(1, gen["startup"][i+1]["lag"] - gen["time_down_t0"] + 1):min(gen["startup"][i+1]["lag"]-1, data["time_periods"]))
        for (i,startup) in enumerate(gen["startup"][1:end-1]))
    ) # (7)

    @constraint(m, pg[g,1] + rg[g,1] - gen["unit_on_t0"]*(gen["power_output_t0"] - gen["power_output_minimum"]) <= gen["ramp_up_limit"]) # (8)
    @constraint(m, gen["unit_on_t0"]*(gen["power_output_t0"] - gen["power_output_minimum"]) - pg[g,1] <= gen["ramp_down_limit"]) # (9)
    @constraint(m, gen["unit_on_t0"]*(gen["power_output_t0"] - gen["power_output_minimum"]) <= gen["unit_on_t0"]*(gen["power_output_maximum"] - gen["power_output_minimum"]) - max(0, gen["power_output_maximum"] - gen["ramp_shutdown_limit"])*wg[g,1]) # (10)
end

balance_con = Dict()
reserve_con = Dict()
for t in time_periods


    balance_con[t] = @constraint(m, 
        sum( pg[g,t] + gen["power_output_minimum"]*ug[g,t] for (g, gen) in data["thermal_generators"] ) +
        sum( pw[g,t] for g in renewable_gens)
        == data["demand"][t]
    ) # (2)

    reserve_con[t] = @constraint(m, sum(rg[g,t] for g in thermal_gens) >= data["reserves"][t]) # (3)

    for (g, gen) in data["thermal_generators"]

        @constraint(m, ug[g,t] >= gen["must_run"]) # (11)

        if t > 1
            @constraint(m, ug[g,t] - ug[g,t-1] == vg[g,t] - wg[g,t]) # (12)
            @constraint(m, pg[g,t] + rg[g,t] - pg[g,t-1] <= gen["ramp_up_limit"]) # (19)
            @constraint(m, pg[g,t-1] - pg[g,t] <= gen["ramp_down_limit"]) # (20)
        end


        if t >= gen["time_up_minimum"] || t == data["time_periods"]
            @constraint(m, sum( vg[g,t2] for t2 in (t-min(gen["time_up_minimum"],data["time_periods"])+1):t) <= ug[g,t])  # (13)
        end

        if t >= gen["time_down_minimum"] || t == data["time_periods"]
            @constraint(m, sum( wg[g,t2] for t2 in (t-min(gen["time_down_minimum"],data["time_periods"])+1):t) <= 1 - ug[g,t])  # (14)
        end

        for (si,startup) in enumerate(gen["startup"][1:end-1])
            if t >= gen["startup"][si+1]["lag"]
                time_range = startup["lag"]:(gen["startup"][si+1]["lag"]-1)
                @constraint(m, delta_sg[g,si,t] <= sum(wg[g,t-i] for i in time_range)) # (15)
            end
        end

        @constraint(m, vg[g,t] == sum( delta_sg[g,i,t] for i in gen_startup_categories[g])) # (16)

        @constraint(m, pg[g,t] + rg[g,t] <= (gen["power_output_maximum"] - gen["power_output_minimum"])*ug[g,t] - max(0, (gen["power_output_maximum"] - gen["ramp_startup_limit"]))*vg[g,t]) # (17)

        if t < data["time_periods"]
            @constraint(m, pg[g,t] + rg[g,t] <= (gen["power_output_maximum"] - gen["power_output_minimum"])*ug[g,t] - max(0, (gen["power_output_maximum"] - gen["ramp_shutdown_limit"]))*wg[g,t+1]) # (18)
        end

        @constraint(m, pg[g,t] == sum((gen["piecewise_production"][l]["mw"] - gen["piecewise_production"][1]["mw"])*lambda_lg[g,l,t] for l in gen_pwl_points[g])) # (21)
        @constraint(m, cg[g,t] == sum((gen["piecewise_production"][l]["cost"] - gen["piecewise_production"][1]["cost"])*lambda_lg[g,l,t] for l in gen_pwl_points[g])) # (22)
        @constraint(m, ug[g,t] == sum(lambda_lg[g,l,t] for l in gen_pwl_points[g])) # (23)
    end

    for (rg, rgen) in data["renewable_generators"]
        @constraint(m, rgen["power_output_minimum"][t] <= pw[rg,t] <= rgen["power_output_maximum"][t]) # (24)
    end
end


println("optimization")


#using Cbc
#optimize!(m, with_optimizer(Cbc.Optimizer, logLevel=1))

#using Cbc
#set_optimizer(m, Cbc.Optimizer)
#set_optimizer_attribute(m, "logLevel", 1)
#optimize!(m)


using Gurobi
set_optimizer(m, Gurobi.Optimizer)
optimize!(m)


# ########################################################################
# ########################################################################
# ########################################################################
# ########################################################################
# ########################################################################
### debut part2
# ########################################################################
# ########################################################################
# ########################################################################
# ########################################################################
# ########################################################################



# ########################################################################
### debut part2
# ########################################################################

u_opt = round.(value.(ug)) 
v_opt = round.(value.(vg))
w_opt = round.(value.(wg))
delta_s_opt = round.(value.(delta_sg))
pg_opt = value.(pg)
rg_opt = value.(rg)
cg_opt = value.(cg)

#Marginal Price
fix.(ug, u_opt; force=true); unset_binary.(ug)
fix.(vg, v_opt; force=true); unset_binary.(vg)
fix.(wg, w_opt; force=true); unset_binary.(wg)
fix.(delta_sg, delta_s_opt; force=true); unset_binary.(delta_sg)

optimize!(m)

MP_prices = [dual(balance_con[t]) for t in time_periods]
mu_MP = [-dual(reserve_con[t]) for t in time_periods] # Save reserve prices
println("Marginal Prices (Energy): ", MP_prices)

#Approximate Convex Hull Price
println("\n--- Computing Approximate Convex Hull Prices (ACHP) ---")

unfix.(ug); unfix.(vg); unfix.(wg); unfix.(delta_sg)

set_lower_bound.(ug, 0.0); set_upper_bound.(ug, 1.0)
set_lower_bound.(vg, 0.0); set_upper_bound.(vg, 1.0)
set_lower_bound.(wg, 0.0); set_upper_bound.(wg, 1.0)
set_lower_bound.(delta_sg, 0.0); set_upper_bound.(delta_sg, 1.0)

optimize!(m)

ACHP_prices = [dual(balance_con[t]) for t in time_periods]
mu_ACHP = [-dual(reserve_con[t]) for t in time_periods] # Save reserve prices
println("Approximate Convex Hull Prices (Energy): ", ACHP_prices)

#Plots
p_prices = plot(
    collect(time_periods), MP_prices,
    label="Marginal Prices (MP)", 
    marker=:circle, 
    linewidth=2,
    xlabel="Time Period (h)", 
    ylabel="Price (\$/MWh)",
    title="Evolution of Market Prices: MP vs. ACHP", 
    legend=:topleft,
    xticks=collect(time_periods), 
    grid=true, 
    framestyle=:box,
    color=:blue
)

plot!(
    p_prices, 
    collect(time_periods), ACHP_prices,
    label="Approx. Convex Hull Prices (ACHP)", 
    marker=:square,
    linewidth=2, 
    linestyle=:dash,
    color=:red
)


savefig(p_prices, "price_comparison_part2.pdf")
println("Plot successfully saved as 'price_comparison_part2.pdf'")
display(p_prices)

#PART 2.2 LOC
println("\n--- Computing Loss Opportunity Costs (LOC) ---")

function compute_loc(g, gen, data, λ_prices, μ_prices, u_m, d_m, p_m, r_m, c_m)
    T = data["time_periods"]
    tp = 1:T
    pmin = gen["power_output_minimum"]
    noload = gen["piecewise_production"][1]["cost"]
    sc_g = 1:length(gen["startup"])
    pp_g = 1:length(gen["piecewise_production"])

    ac_profit = sum(
        λ_prices[t] * (p_m[g,t] + pmin * u_m[g,t]) +
        μ_prices[t] * r_m[g,t] -
        c_m[g,t] - noload * u_m[g,t] -
        sum(gen["startup"][i]["cost"] * d_m[g,i,t] for i in sc_g)
        for t in tp
    )

    sub = Model(Gurobi.Optimizer)
    set_optimizer_attribute(sub, "OutputFlag", 0)

    @variable(sub, cg_s[tp])
    @variable(sub, pg_s[tp] >= 0)
    @variable(sub, rg_s[tp] >= 0)
    @variable(sub, ug_s[tp], Bin)
    @variable(sub, vg_s[tp], Bin)
    @variable(sub, wg_s[tp], Bin)
    @variable(sub, ds_s[sc_g, tp], Bin)
    @variable(sub, 0 <= lam_s[pp_g, tp] <= 1)

    @objective(sub, Max,
        sum(λ_prices[t] * (pg_s[t] + pmin * ug_s[t]) +
            μ_prices[t] * rg_s[t] -
            cg_s[t] - noload * ug_s[t] -
            sum(gen["startup"][i]["cost"] * ds_s[i,t] for i in sc_g)
            for t in tp)
    )

    if gen["unit_on_t0"] == 1
        @constraint(sub, sum((ug_s[t]-1) for t in 1:min(T, gen["time_up_minimum"] - gen["time_up_t0"])) == 0)
    else
        @constraint(sub, sum(ug_s[t] for t in 1:min(T, gen["time_down_minimum"] - gen["time_down_t0"])) == 0)
    end

    @constraint(sub, ug_s[1] - gen["unit_on_t0"] == vg_s[1] - wg_s[1])

    @constraint(sub, 0 == sum(sum(ds_s[i,t] for t in max(1, gen["startup"][i+1]["lag"] - gen["time_down_t0"] + 1):min(gen["startup"][i+1]["lag"]-1, T)) for (i, startup) in enumerate(gen["startup"][1:end-1])))

    @constraint(sub, pg_s[1] + rg_s[1] - gen["unit_on_t0"]*(gen["power_output_t0"] - pmin) <= gen["ramp_up_limit"])
    @constraint(sub, gen["unit_on_t0"]*(gen["power_output_t0"] - pmin) - pg_s[1] <= gen["ramp_down_limit"])
    @constraint(sub, gen["unit_on_t0"]*(gen["power_output_t0"] - pmin) <= gen["unit_on_t0"]*(gen["power_output_maximum"] - pmin) - max(0, gen["power_output_maximum"] - gen["ramp_shutdown_limit"])*wg_s[1])

    for t in tp
        @constraint(sub, ug_s[t] >= gen["must_run"])

        if t > 1
            @constraint(sub, ug_s[t] - ug_s[t-1] == vg_s[t] - wg_s[t])
            @constraint(sub, pg_s[t] + rg_s[t] - pg_s[t-1] <= gen["ramp_up_limit"])
            @constraint(sub, pg_s[t-1] - pg_s[t] <= gen["ramp_down_limit"])
        end

        if t >= gen["time_up_minimum"] || t == T
            @constraint(sub, sum(vg_s[t2] for t2 in (t-min(gen["time_up_minimum"], T)+1):t) <= ug_s[t])
        end

        if t >= gen["time_down_minimum"] || t == T
            @constraint(sub, sum(wg_s[t2] for t2 in (t-min(gen["time_down_minimum"], T)+1):t) <= 1 - ug_s[t])
        end

        for (si, startup) in enumerate(gen["startup"][1:end-1])
            if t >= gen["startup"][si+1]["lag"]
                @constraint(sub, ds_s[si,t] <= sum(wg_s[t-i] for i in startup["lag"]:(gen["startup"][si+1]["lag"]-1)))
            end
        end

        @constraint(sub, vg_s[t] == sum(ds_s[i,t] for i in sc_g))

        @constraint(sub, pg_s[t] + rg_s[t] <= (gen["power_output_maximum"] - pmin)*ug_s[t] - max(0, (gen["power_output_maximum"] - gen["ramp_startup_limit"]))*vg_s[t])

        if t < T
            @constraint(sub, pg_s[t] + rg_s[t] <= (gen["power_output_maximum"] - pmin)*ug_s[t] - max(0, (gen["power_output_maximum"] - gen["ramp_shutdown_limit"]))*wg_s[t+1])
        end

        @constraint(sub, pg_s[t] == sum((gen["piecewise_production"][l]["mw"] - gen["piecewise_production"][1]["mw"])*lam_s[l,t] for l in pp_g))
        @constraint(sub, cg_s[t] == sum((gen["piecewise_production"][l]["cost"] - gen["piecewise_production"][1]["cost"])*lam_s[l,t] for l in pp_g))
        @constraint(sub, ug_s[t] == sum(lam_s[l,t] for l in pp_g))
    end

    optimize!(sub)
    
    return max(0.0, objective_value(sub) - ac_profit)
end

loc_MP = Dict()
loc_ACHP = Dict()

for (g, gen) in data["thermal_generators"]
    loc_MP[g] = compute_loc(g, gen, data, MP_prices, mu_MP, u_opt, delta_s_opt, pg_opt, rg_opt, cg_opt)
    loc_ACHP[g] = compute_loc(g, gen, data, ACHP_prices, mu_ACHP, u_opt, delta_s_opt, pg_opt, rg_opt, cg_opt)
end

total_loc_MP = sum(values(loc_MP))
total_loc_ACHP = sum(values(loc_ACHP))

println("-------------------------------------------------")
println("Total System LOC (Marginal Pricing): \$", round(total_loc_MP, digits=2))
println("Total System LOC (ACHP):             \$", round(total_loc_ACHP, digits=2))
println("-------------------------------------------------")