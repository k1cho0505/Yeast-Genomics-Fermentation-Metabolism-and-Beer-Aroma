# Beer Flavor Molecule Optimization 1.13.1

This English desktop edition runs the concentration-based workflow used in the report.

## Start on Windows

1. Extract the entire ZIP.
2. Install Python 3.10 or later with **Tcl/Tk and IDLE** enabled.
3. Double-click **Run Beer Flavor Molecule Optimization.cmd**.

From PowerShell in the extracted folder, you can also run:

```powershell
py -3 -B -X utf8 app.py
```

The program uses the Python standard library.

## Compare a sample

Enter the 11 compound concentrations manually or select one of the 27 simulated examples. Use `<0.02` for a concentration below the stated detection limit. Select **Apply** to rank 26 alcoholic reference samples and compare them against the input. The optional ABV field determines which detection thresholds the model uses.

For manual input, select **Clear** or edit the concentrations in a simulated example. Fill all 11 fields and select **Apply**. **Projected** and **Change** show a joint model estimate, and the score shows its predicted effect. The search considers changes of up to 15% of each starting concentration toward the selected reference. It holds ABV and non-detect limits fixed and checks for improvement at both ends of the threshold range. These bounds are model settings. Validate process feasibility and sensory effects with paired trials before applying a treatment. To evaluate measured treatments, select **Load Trials**.

For the report demonstration, select **Target +10 pp · Amber ale** and then **Apply**. The fit against **Amber Ale · 14** rises from **86.98% to 98.60%** in the simulated trials. **Aroma & Treatment Details** shows the conditions, batch results, and checks behind the selection.

## Use measured treatment trials

Select **Load Trials** after entering a measured sample. The JSON structure is the same as the original desktop release. Use `dataset_kind: measured_trials`, include `sample` (CSV text with `compound,value,unit`), `abv`, `review`, and `candidates`. The `review` object records `source`, `paired_blind`, `same_recipe`, and `operator_reviewed`. Each candidate supplies `name`, `treatment` (`method`, `conditions`, `jointly_applied`), and at least three independent `trials`. Each trial includes `batch`, `before`, `after`, `abv_before`, `abv_after`, `taste_before`, and `taste_after`. The two taste objects report `balance`, `body`, `harshness`, and `off_flavour` on a 0–10 scale.

The app ranks measured treatments that pass the paired chemistry, sensory, ABV, and threshold checks. **Save Results** exports the comparison and selected treatment as JSON.
