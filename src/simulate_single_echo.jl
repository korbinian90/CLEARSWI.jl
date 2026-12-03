function simulate_single_echo_mag(mag, TEs, TE_SE=mean(TEs))
    weighting = get_single_echo_weighting(TEs, TE_SE)
    weighting = to_dim(weighting, Val(4))
    return dropdims(sum(mag .* weighting; dims=4); dims=4)
end

function get_single_echo_weighting(TEs, TE_SE)
    if TE_SE < TEs[1] || TE_SE > TEs[end]
        error("Not possible to simulate TE=$TE_SE from [$(join(TEs, ", "))] !")
    end
    all(==(TEs[1]), TEs) && return ones(length(TEs)) # identical echo times, e.g. EPI repetitions
    start_ME, end_ME = echo_intervals(TEs)
    echowidth_sim = 2min(end_ME[end] - TE_SE, TE_SE - start_ME[1])

    echostart_sim = TE_SE - echowidth_sim / 2
    echoend_sim = TE_SE + echowidth_sim / 2

    return get_single_echo_weighting(TEs, echostart_sim, echoend_sim)
end

# the fraction of each echo's interval that the simulated echo covers
function get_single_echo_weighting(TEs, echostart_sim, echoend_sim)
    start_ME, end_ME = echo_intervals(TEs)
    if any(end_ME .<= start_ME) || (echostart_sim + 1e-5) < start_ME[1] || (echoend_sim - 1e-5) > end_ME[end] || (echoend_sim - echostart_sim + 1e-5) < minimum(end_ME .- start_ME)
        error("Not possible to simulate [$(echostart_sim);$(echoend_sim)] from [$(join(TEs, ", "))] !")
    end
    covered = max.(0, min.(end_ME, echoend_sim) .- max.(start_ME, echostart_sim))
    return covered ./ (end_ME .- start_ME)
end

# Each echo stands for the time from halfway to the previous echo to halfway to the next one
function echo_intervals(TEs)
    middle = (TEs[1:end-1] .+ TEs[2:end]) ./ 2
    start_ME = [TEs[1] - (TEs[2] - TEs[1]) / 2; middle]
    end_ME = [middle; TEs[end] + (TEs[end] - TEs[end-1]) / 2]
    return start_ME, end_ME
end
