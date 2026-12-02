"""Carry terminal thermal intervals into the final retained-sign block on that circle."""
import json
from pathlib import Path


ROOT = Path(__file__).parent


def row(side, period, start, upper):
    blocks = period//2-start
    floor = 4.**(1-blocks)
    mismatch = max(0.,(1-upper/floor)/2)
    return dict(side=side,period=period,start=start,unit_blocks=blocks,
                terminal_u_upper=upper,previous_envelope_over_W_lower=floor,
                last_mismatch_lower=mismatch,last_envelope_relative_loss_lower=1.5*mismatch)


def analyze():
    fine = json.loads((ROOT/"mixed_odd_deeper_slice_data/joint-bounds.json").read_text())["by_period"]
    tiny = json.loads((ROOT/"mixed_character_overlap_data/summary.json").read_text())
    signed = tiny["columns"].index("S")
    rows = []
    for period in (8,10):
        upper = fine[str(period)]["calibrated"]["u"][1]
        rows.append(row(6,period,period//2-2,upper))
    for period in (4,8):
        stats = tiny["periods"][str(period)]["combined"]["primary_working_intervals"]
        result = row(2,period,1,stats[signed][1])
        overlap_lower = stats[tiny["columns"].index("A")][0]
        q_lower = stats[tiny["columns"].index("Q")][0]
        l_upper = stats[tiny["columns"].index("L")][1]
        deficit_lower = overlap_lower+max(0.,q_lower-l_upper)/period
        lower = [deficit_lower/(2*4**j) for j in range(result["unit_blocks"])]
        # Before the first merge the arm starts at the original reference.
        # Cover the circle with equal disjoint arms and telescope their product.
        prefix = result["start"]+1
        if period%prefix==0:
            lower[0] = max(lower[0],prefix*(1-l_upper)/(2*period))
        lower[-1] = max(lower[-1],result["last_mismatch_lower"])
        product = 1.
        for p in lower:
            product *= 1-1.5*p
        result.update(overlap_lower=overlap_lower, character_deficit_lower=deficit_lower,
                      mismatch_lowers=lower,
                      mean_mismatch_lower=sum(lower)/len(lower),
                      whole_envelope_over_W_upper=product)
        rows.append(result)
    control = json.loads((ROOT/"mixed_odd_paired_blocks.json").read_text())["z2_circles"]
    for values in control.values():
        prev = values[-2]["active_over_W"] if len(values)>1 else 1.
        last = values[-1]
        exact = (1-last["H_over_W"]/prev)/2
        assert abs(last["mean_conflict"]-exact)<1e-12
        assert exact >= max(0.,(1-last["H_over_W"]*4**(len(values)-1))/2)-1e-13
    return rows


if __name__ == "__main__":
    rows = analyze()
    Path(__file__).with_suffix(".json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    for r in rows:
        print(r["side"],r["period"],r["start"],r["last_mismatch_lower"],r["last_envelope_relative_loss_lower"])
        if "mismatch_lowers" in r:
            print(r["mismatch_lowers"],r["mean_mismatch_lower"],r["whole_envelope_over_W_upper"])
