# Forecast from this pooled run only. A small estimated bias can make the
# projection unstable. Wait for 30 s of sampling and adequate influence.
const MAX_SECONDS = 3600 * LIMITS["max_hours"]

function decision(s,sec; limit=MAX_SECONDS)
    Pooled.passed(s,LIMITS) && return :resolved
    sec >= limit && return :skipped
    if sec >= 30 && s.influence<=LIMITS["influence"] && 0 < s.rel < Inf
        projected = sec * (s.rel/LIMITS["relative_se"])^2
        projected > limit && return :skipped
    end
    :pending
end

function updated(status,summaries,sec)
    map(status,summaries) do prev,s
        prev==:skipped ? prev : decision(s,sec)
    end
end
