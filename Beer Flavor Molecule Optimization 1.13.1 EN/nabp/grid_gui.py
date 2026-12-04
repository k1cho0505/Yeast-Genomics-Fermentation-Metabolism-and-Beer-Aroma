"""One-screen concentration entry, candidate comparison, and guarded correction."""
import json
import tkinter as tk
from datetime import datetime
from decimal import Decimal, DecimalException
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from tkinter.scrolledtext import ScrolledText

from . import DISPLAY_NAME as APP
from .aroma import FAMILIES, key_for
from .bounded_correction import bounded_plan
from .chem_demo import profile
from .craft_panel import COMPOUNDS, STUDY, compare
from .grid_examples import EXAMPLES
from .projected_correction import project_correction
from .windows import set_dpi_awareness


INPUT_HINT = "Enter all 11 values. For a non-detect with a known limit, enter <0.02."
EXAMPLE_PROMPT = "Choose a simulated example"


def table(parent,columns,headings,widths,height):
    frame=ttk.Frame(parent,style="Grid.TFrame")
    tree=ttk.Treeview(frame,columns=columns,show="headings",height=height,selectmode="browse",style="Grid.Treeview")
    scrollbar=ttk.Scrollbar(frame,orient="vertical",command=tree.yview)
    tree.configure(yscrollcommand=scrollbar.set)
    scrollbar.pack(side="right",fill="y")
    tree.pack(side="left",fill="both",expand=True)
    for idx,(key,label,width) in enumerate(zip(columns,headings,widths)):
        tree.heading(key,text=label)
        tree.column(key,width=width,minwidth=85 if idx==0 else width,stretch=idx==0,
                    anchor="w" if idx==0 else "center")
    return frame,tree


class GridApp(ttk.Frame):
    def __init__(self,root):
        super().__init__(root,style="Grid.TFrame",padding=(20,14,20,12))
        self.pack(fill="both",expand=True)
        self.root=root
        self.fields={name:tk.StringVar() for name in COMPOUNDS}
        self.entries={}
        self.updating_inputs=False
        self.unit=tk.StringVar(value="mg/L")
        self.previous_unit="mg/L"
        self.abv=tk.StringVar()
        self.example=tk.StringVar(value="")
        self.input_note=tk.StringVar(value=INPUT_HINT)
        self.result_line=tk.StringVar(value="Enter concentrations, then select Apply.")
        self.score=tk.StringVar(value="—")
        self.goal_note=tk.StringVar()
        self.plan_note=tk.StringVar()
        self.demo=None
        self.trials=None
        self.result=None
        self.snapshot=None
        self.current_plan=None
        self.current_projection=None
        self.projection_cache={}
        self.build()
        for field in (*self.fields.values(), self.abv):
            field.trace_add("write", self.input_changed)

    def build(self):
        bar=ttk.Frame(self,style="Grid.TFrame")
        bar.pack(fill="x",pady=(0,12))
        ttk.Label(bar,text=APP,style="Grid.Title.TLabel").pack(side="left")
        ttk.Button(bar,text="Model & Evidence",command=self.model_evidence).pack(side="right")
        ttk.Button(bar,text="Load Trials",command=self.load_trials).pack(side="right",padx=8)
        panels=ttk.Frame(self,style="Grid.TFrame")
        panels.pack(fill="both",expand=True)
        panels.columnconfigure(0,weight=41,uniform="content")
        panels.columnconfigure(2,weight=59,uniform="content")
        panels.rowconfigure(0,weight=1)
        left=ttk.Frame(panels,style="Grid.TFrame",padding=(0,0,14,0))
        right=ttk.Frame(panels,style="Grid.TFrame",padding=(14,0,0,0))
        left.grid(row=0,column=0,sticky="nsew")
        ttk.Separator(panels,orient="vertical").grid(row=0,column=1,sticky="ns")
        right.grid(row=0,column=2,sticky="nsew")
        self.build_input(left)
        self.build_results(right)

    def build_input(self,parent):
        ttk.Label(parent,text="Base Concentrations",style="Grid.Heading.TLabel").pack(anchor="w")
        controls=ttk.Frame(parent,style="Grid.TFrame")
        controls.pack(fill="x",pady=(8,8))
        picker=ttk.Combobox(controls,textvariable=self.example,state="readonly",
                            values=tuple(example.name for example in EXAMPLES),width=23,height=17)
        picker.pack(side="left",fill="x",expand=True)
        picker.set(EXAMPLE_PROMPT)
        picker.bind("<<ComboboxSelected>>",self.apply_example)
        ttk.Button(controls,text="Clear",command=self.clear).pack(side="right",padx=(7,0))
        measures=ttk.Frame(parent,style="Grid.TFrame")
        measures.pack(fill="x",pady=(0,10))
        ttk.Label(measures,text="Unit",style="Grid.TLabel").pack(side="left")
        units=ttk.Combobox(measures,textvariable=self.unit,state="readonly",values=("mg/L","µg/L"),width=6)
        units.pack(side="left",padx=(5,11))
        units.bind("<<ComboboxSelected>>",self.change_unit)
        ttk.Label(measures,text="ABV (optional)",style="Grid.TLabel").pack(side="left")
        ttk.Entry(measures,textvariable=self.abv,width=7).pack(side="left",padx=5)
        footer=ttk.Frame(parent,style="Grid.TFrame")
        footer.pack(side="bottom",fill="x",pady=(7,0))
        ttk.Button(footer,text="Apply",command=self.apply,style="Grid.Action.TButton").pack(side="right")
        ttk.Label(parent,textvariable=self.input_note,style="Grid.Muted.TLabel",wraplength=340).pack(
            side="bottom",anchor="w",pady=(9,0))
        container=ttk.Frame(parent,style="Grid.TFrame")
        container.pack(fill="both",expand=True)
        self.canvas=tk.Canvas(container,bg="#fbfcfd",highlightthickness=0)
        scroll=ttk.Scrollbar(container,orient="vertical",command=self.canvas.yview)
        scroll.pack(side="right",fill="y")
        self.canvas.pack(side="left",fill="both",expand=True)
        self.canvas.configure(yscrollcommand=scroll.set)
        self.grid_body=ttk.Frame(self.canvas,style="Grid.TFrame")
        anchor=self.canvas.create_window((0,0),window=self.grid_body,anchor="nw")
        self.grid_body.bind("<Configure>",lambda _e:self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.canvas.bind("<Configure>",lambda event:self.canvas.itemconfigure(anchor,width=event.width))
        frame=self.grid_body
        frame.columnconfigure(0,weight=1)
        ttk.Label(frame,text="Compound",style="Grid.Muted.TLabel").grid(
            row=0,column=0,sticky="w",pady=(0,4))
        ttk.Label(frame,text="Concentration",style="Grid.Muted.TLabel").grid(row=0,column=1,sticky="e",padx=4)
        for index,name in enumerate(COMPOUNDS,1):
            self.amount_row(frame,index,name)

    def amount_row(self,frame,index,name):
        label=ttk.Label(frame,text=name,style="Grid.Field.TLabel")
        label.grid(row=index,column=0,sticky="w")
        field=ttk.Entry(frame,textvariable=self.fields[name],width=11,justify="right")
        self.entries[name]=field
        field.grid(row=index,column=1,sticky="e",padx=4,pady=1)
        field.bind("<Return>",lambda _event:self.apply())
        field.bind("<FocusIn>",lambda _event,f=field:self.ensure_visible(f))
        for widget in (label,field):
            widget.bind("<MouseWheel>",self.scroll_inputs)

    def scroll_inputs(self,event):
        self.canvas.yview_scroll(-1 if event.delta>0 else 1,"units")

    def ensure_visible(self,field):
        height=self.grid_body.winfo_height()
        if height>0:
            top=field.winfo_y()
            bottom=top+field.winfo_height()
            visible_top=self.canvas.canvasy(0)
            visible_bottom=self.canvas.canvasy(self.canvas.winfo_height())
            if top<visible_top:
                self.canvas.yview_moveto(top/height)
            elif bottom>visible_bottom:
                self.canvas.yview_moveto((bottom-self.canvas.winfo_height()+7)/height)

    def change_unit(self,_event=None):
        unit=self.unit.get()
        if unit==self.previous_unit:
            return
        multiplier=Decimal(1000 if unit=="µg/L" else ".001")
        converted={}
        try:
            for name,field in self.fields.items():
                value=field.get().strip()
                if not value or value.casefold() in {"nd","미검출","미측정","unknown","모름"}:
                    continue
                marker="<" if value.startswith("<") else ""
                magnitude=Decimal(value[len(marker):].strip().replace(",","."))
                if not magnitude.is_finite():
                    raise ValueError
                text=format(magnitude*multiplier,"f")
                converted[name]=marker+(text.rstrip("0").rstrip(".") if "." in text else text)
        except (DecimalException,ValueError):
            self.unit.set(self.previous_unit)
            self.input_note.set("Enter valid concentrations before changing units.")
            return
        self.set_inputs(converted)
        self.previous_unit=unit
        self.invalidate()
        self.input_note.set("Concentrations converted. Select Apply.")

    def build_results(self,parent):
        ttk.Label(parent,text="Closest Reference Beers",style="Grid.Heading.TLabel").pack(anchor="w")
        ttk.Label(parent,textvariable=self.result_line,style="Grid.Muted.TLabel",wraplength=385).pack(anchor="w",pady=(4,7))
        ranks,self.ranks=table(parent,("beer","abv","score"),("Reference beer","ABV","Aroma fit"),(150,65,83),3)
        ranks.pack(fill="x")
        self.ranks.bind("<<TreeviewSelect>>",self.select_target)
        footer=ttk.Frame(parent,style="Grid.TFrame")
        footer.pack(side="bottom",fill="x",pady=(6,0))
        ttk.Button(footer,text="Aroma & Treatment Details",command=self.details).pack(side="left")
        ttk.Button(footer,text="Save Results",command=self.save).pack(side="right")
        outcome=ttk.Frame(parent,style="Grid.TFrame")
        outcome.pack(fill="x",pady=(5,0))
        ttk.Label(outcome,textvariable=self.score,style="Grid.Score.TLabel").pack(side="left")
        ttk.Label(outcome,textvariable=self.goal_note,style="Grid.Muted.TLabel",justify="right").pack(side="right")
        ttk.Label(parent,textvariable=self.plan_note,style="Grid.Muted.TLabel",wraplength=375).pack(anchor="w",pady=(0,4))
        moves,self.moves=table(parent,("compound","original","reference","treated","delta"),
                               ("Compound","Base","Reference","Treated","Change"),(150,76,85,82,79),5)
        self.moves.configure(style="Compact.Grid.Treeview")
        self.moves.tag_configure("changed",foreground="#086760",background="#e6f5f0")
        self.moves.tag_configure("alternate",background="#f5f8f9")
        moves.pack(fill="both",expand=True)

    def invalidate(self):
        self.result=None
        self.snapshot=None
        self.current_plan=None
        self.current_projection=None
        self.projection_cache.clear()
        self.ranks.delete(*self.ranks.get_children())
        self.moves.delete(*self.moves.get_children())
        self.moves.heading("treated",text="Treated")
        self.moves.heading("delta",text="Change")
        self.result_line.set("Select Apply to compare the current input.")
        self.score.set("—")
        self.goal_note.set("")
        self.plan_note.set("")

    def input_changed(self,*_):
        if self.updating_inputs:
            return
        if self.demo is not None:
            self.demo=None
            self.trials=None
            self.example.set(EXAMPLE_PROMPT)
            self.input_note.set("Switched to manual input. Select Apply to compare your values.")
        elif self.result is not None:
            self.input_note.set("Concentrations changed. Select Apply.")
        if self.result is not None:
            self.invalidate()

    def set_inputs(self,values,abv=None):
        self.updating_inputs=True
        try:
            for name,value in values.items():
                self.fields[name].set(str(value))
            if abv is not None:
                self.abv.set(abv)
        finally:
            self.updating_inputs=False

    def clear(self):
        self.set_inputs(dict.fromkeys(self.fields,""),abv="")
        self.example.set(EXAMPLE_PROMPT)
        self.demo=None
        self.trials=None
        self.invalidate()
        self.canvas.yview_moveto(0)
        self.input_note.set(INPUT_HINT)

    def apply_example(self,_event=None):
        entry=next((x for x in EXAMPLES if x.name==self.example.get()),None)
        if not entry:
            return
        self.clear()
        self.example.set(entry.name)
        self.demo=entry
        self.trials=entry.evidence()
        self.unit.set("mg/L")
        self.previous_unit="mg/L"
        self.set_inputs(entry.values,abv=f"{entry.abv:g}")
        self.input_note.set("The example filled all concentration fields. Select Apply.")

    def input_snapshot(self):
        return ({name:field.get().strip() for name,field in self.fields.items() if field.get().strip()},
                self.unit.get(),self.abv.get().strip())

    def apply(self):
        snapshot=self.input_snapshot()
        values,unit,abv=snapshot
        if not values:
            self.invalidate()
            self.input_note.set(INPUT_HINT)
            self.entries[COMPOUNDS[0]].focus_set()
            return
        try:
            rows=profile(*((name,amount,unit) for name,amount in values.items()))
            normalized_abv=abv.removesuffix("%").strip() or abv
            result=compare(rows,abv=normalized_abv,demo=self.demo is not None)
        except ValueError as exc:
            self.invalidate()
            self.input_note.set(str(exc))
            return
        self.ranks.delete(*self.ranks.get_children())
        self.current_plan=None
        self.current_projection=None
        self.projection_cache.clear()
        self.result,self.snapshot=result,snapshot
        for candidate in result["ranked_targets"]:
            self.ranks.insert("","end",iid=candidate["id"],
                              values=(candidate["name"],f"{candidate['abv']:g}%",f"{candidate['score']:.2f}%"))
        if result["ranked_targets"]:
            self.ranks.selection_set(result["ranked_targets"][0]["id"])
        missing=result["missing_compounds"]
        if missing:
            first=missing[0]
            extra=f" (+{len(missing)-1} more)" if len(missing)>1 else ""
            self.input_note.set(f"Enter a concentration or detection limit for {first}{extra}.")
            self.result_line.set(f"{len(result['common_panel'])}/{len(COMPOUNDS)} compounds ready for comparison")
            self.entries[first].focus_set()
        else:
            tag="Simulated example · " if self.demo else "Manual comparison · "
            self.result_line.set(f"{tag}{len(COMPOUNDS)} compounds · {len(STUDY['samples'])} references")
            self.input_note.set("Select another beer to compare against its concentrations.")
        self.select_target()

    def target(self):
        if self.result is None:
            return None
        selection=self.ranks.selection()
        return next((t for t in self.result["ranked_targets"] if selection and t["id"]==selection[0]),None)

    def select_target(self,_event=None):
        target=self.target()
        self.moves.delete(*self.moves.get_children())
        if not target:
            self.current_plan=None
            self.current_projection=None
            self.goal_note.set("")
            if self.result is not None and not self.result["ranked_targets"]:
                self.score.set("Ranking unavailable")
                self.plan_note.set(f"Enter concentrations or detection limits for all {len(COMPOUNDS)} compounds."
                                   if self.result["missing_compounds"] else "The current values produce no comparable aroma signal.")
            return
        evaluated=bounded_plan(self.result,target,self.trials)
        self.current_plan=evaluated
        plan=evaluated["plan"]
        unit=self.unit.get()
        goal=evaluated["goal_score"]
        self.current_projection=None
        if self.trials is None and self.result["mode"]=="user_data":
            target_id=target["id"]
            if target_id not in self.projection_cache:
                self.projection_cache[target_id]=project_correction(self.result,target,goal)
            estimate=self.projection_cache[target_id]
            self.current_projection=estimate
            self.score.set(f"{estimate['before']:.2f}% → {estimate['after']:.2f}%")
            self.goal_note.set(f"Target {goal:.2f}%\nModel estimate")
            if estimate["changes"]:
                self.plan_note.set(
                    f"{unit} · +{estimate['delta']:.2f} pp · {len(estimate['changes'])}/{len(COMPOUNDS)} changed. "
                    "Validate with paired trials."
                )
            else:
                self.plan_note.set(f"{unit} · No improving change found within the model limits.")
            self.render_comparison(target,estimate)
            return
        if not plan:
            status="Review trial data" if self.trials else "Comparison only"
        elif evaluated["ceiling_gain_pp"] < evaluated["requested_gain_pp"]-1e-8:
            status=(f"{evaluated['shortfall_pp']:.2f} pp to 100%" if plan and not evaluated["goal_reached"]
                    else f"Max gain: +{evaluated['ceiling_gain_pp']:.2f} pp")
        elif evaluated["goal_reached"]:
            status="Target met"
        else:
            status=f"{evaluated['shortfall_pp']:.2f} pp short"
        self.goal_note.set(f"Target {goal:.2f}%\n{status}")
        if not plan:
            self.score.set(f"{target['score']:.2f}%")
            if self.trials:
                reason=evaluated["notes"][0].split(" · ")[-1] if evaluated["notes"] else "No treatment passed the trial checks."
                self.plan_note.set(f"{unit} · {reason}")
            else:
                self.plan_note.set(f"{unit} · Ref. gap = reference minus base. Load Trials for treatment values.")
        else:
            self.score.set(f"{plan['before']:.2f}% → {plan['after']:.2f}%")
            evidence="simulated" if plan["evidence"]=="synthetic_demo" else "measured"
            count=len(plan["changes"])
            self.plan_note.set(f"{unit} · +{plan['delta']:.2f} pp · {count}/{len(COMPOUNDS)} changed · {plan['n']} {evidence} batches")
        self.render_comparison(target,plan)

    def render_comparison(self,target,plan):
        factor=1000 if self.unit.get()=="mg/L" else 1
        measurements=plan["measurements"] if plan else {}
        self.moves.heading("treated",text="Projected" if self.current_projection else "Treated")
        self.moves.heading("delta",text="Change" if plan else "Ref. gap")
        for index,name in enumerate(COMPOUNDS):
            key=key_for(name)
            sample=self.result["sample"]["rows"][key]
            reference=target["rows"][key]
            row=measurements.get(key)
            before=f"{sample['value']/factor:.4g}" if sample["status"]=="measured" else f"<{sample['lod']/factor:.4g}"
            after,delta,tag="—","—","alternate" if index%2 else ""
            if row and row["status"]=="ND":
                after=f"<{row['lod']/factor:.4g}"
            elif row:
                after=f"{row['after']/factor:.4g}"
                if abs(row["delta"])>1e-8:
                    delta,tag=f"{row['delta']/factor:+.4g}","changed"
                else:
                    delta="0"
            elif plan is None and sample["status"]=="measured":
                gap=(reference["value"]-sample["value"])/factor
                delta=f"{gap:+.4g}" if gap else "0"
            self.moves.insert("","end",iid=key,tags=(tag,),
                              values=(name,before,f"{reference['value']/factor:.5g}",after,delta))

    def load_trials(self):
        path=filedialog.askopenfilename(parent=self,title="Load Treatment Trials",filetypes=[("Treatment trial data","*.json")])
        if not path:
            return
        try:
            data=json.loads(Path(path).read_text(encoding="utf-8-sig"))
            if not isinstance(data,dict) or data.get("dataset_kind")!="measured_trials":
                raise ValueError("Use the measured_trials data format.")
            if self.demo:
                raise ValueError("Select Clear and enter the measured base concentrations before loading trial data.")
            self.trials=data
            self.invalidate()
            self.input_note.set("Trial data loaded. Select Apply with the measured concentrations and ABV.")
        except (ValueError,OSError) as exc:
            messagebox.showerror("Trial Data Error",str(exc),parent=self)

    def show_text(self,title,lines):
        win=tk.Toplevel(self)
        win.title(title)
        win.geometry("680x470")
        box=ScrolledText(win,wrap="word",font=("Segoe UI",10),padx=12,pady=10)
        box.pack(fill="both",expand=True)
        box.insert("1.0","\n".join(lines))
        box.configure(state="disabled")

    def details(self):
        if self.result is None:
            return
        target=self.target()
        lines=[]
        if target:
            low,high=target["range"]
            lines.extend([f"{target['name']} · Aroma fit {target['score']:.2f}%",
                          f"Reference ABV {target['abv']:g}% · {STUDY['citation']}",
                          f"Threshold and non-detect sensitivity {low:.1f}–{high:.1f}% · {self.result['rank_stability']}"])
            if target["including_ethanol"]:
                lines.append(f"Indicative fit including ethanol aroma {target['including_ethanol']['score']:.1f}%")
        if self.current_plan:
            evaluation=self.current_plan
            plan=evaluation["plan"]
            lines.extend(["",f"{APP} · Requested fit gain +{evaluation['requested_gain_pp']:g} pp",
                          f"Current target {evaluation['goal_score']:.2f}% · Maximum possible gain {evaluation['ceiling_gain_pp']:.2f} pp"])
            if evaluation["tested_count"]:
                lines.extend(["",f"Joint treatments tested: {evaluation['tested_count']} · Passed review: {evaluation['valid_count']}"])
            if plan:
                treatment=plan["treatment"]
                evidence="Simulated demonstration" if plan["evidence"]=="synthetic_demo" else "Measured chemistry and paired sensory trials for this recipe"
                lines.extend(["",f"Selected treatment: {plan['name']} · {evidence}",f"Trial source: {plan['source']}",
                              f"Method: {treatment['method']}",f"Jointly applied conditions: {treatment['conditions']}",
                              f"Compounds changing in the same direction in every batch: {len(plan['consistent_changes'])}",
                              "Aroma families closer to the reference: "+", ".join(FAMILIES[key] for key in plan["improved_families"]),
                              f"Fit improvement across batches: +{plan['worst_batch_delta']:.2f} to +{plan['max_batch_delta']:.2f} pp",
                              f"Smallest gain at the ends of the threshold range: {plan['worst_sensitivity_delta']:+.2f} pp",
                              f"Mean treated ABV {plan['mean_abv_after']:g}% · Balance, body, harshness and off-flavor checks passed",
                              "The table shows mean concentration changes across trial batches.",
                              "", "Passing treatments with the best fit for their amount of change"])
                for option in evaluation["frontier"]:
                    lines.append(f"{option['name']} · {option['after']:.2f}% · {len(option['changes'])} compounds changed"
                                 f" · Largest batch total of relative concentration changes {100*option['burden']:.1f}%")
                if evaluation["goal_reached"]:
                    lines.append("This treatment uses the smallest concentration changes among those that meet the target.")
                else:
                    lines.append(f"This is the highest score that passed review. It is {evaluation['shortfall_pp']:.2f} pp short of the target.")
            if self.current_plan["notes"]:
                lines+=["","Treatments that did not pass",*self.current_plan["notes"]]
        if estimate:=self.current_projection:
            lines.extend([
                "",
                "Model estimate for manual input",
                f"Aroma fit: {estimate['before']:.2f}% → {estimate['after']:.2f}%",
                f"Target: {estimate['goal_score']:.2f}% · {'Met in the model' if estimate['goal_reached'] else 'Short of target'}",
                f"Search limit: {estimate['relative_cap']:.0%} of each starting concentration, toward the selected reference.",
                "ABV and non-detect limits stay fixed in the model. Candidate changes are checked at both ends of the threshold range.",
                "Projected values describe a joint concentration scenario. Verify it with paired chemistry and sensory trials before applying a treatment.",
            ])
        projection=self.result["full_projection"]["families"]
        lines.extend(["","Estimated base aroma (0–10 model index)"])
        lines.extend(f"{FAMILIES[key]}  {value[1]:.2f}" for key,value in sorted(projection.items(),key=lambda p:-p[1][1]))
        ethanol=self.result["ethanol"]
        if ethanol:
            lines.append(f"Base ABV {ethanol['abv']:g}% · Direct ethanol aroma {ethanol['index']:.2f}/10 (modeled)")
        if target:
            lines.extend(["", "Odor activity (concentration ÷ threshold) · Base / reference"])
            sample = {row["compound"]: row for row in self.result["shared_projection"]["compounds"]}
            reference = {row["compound"]: row for row in target["projection"]["compounds"]}
            for name in COMPOUNDS:
                lines.append(f"{name} · {sample[name]['aroma']}  {sample[name]['oav'][1]:.3g} / {reference[name]['oav'][1]:.3g}")
        if self.result["missing_shared"]:
            lines.extend(["","Used only for base aroma: "+", ".join(self.result["missing_shared"])])
        if self.result["unresolved"]:
            lines.append("Excluded because concentration bounds are unknown: "+", ".join(self.result["unresolved"]))
        self.show_text("Aroma & Treatment Details",lines)

    def model_evidence(self):
        self.show_text("Model & Evidence",[
            STUDY["citation"], STUDY["source"], "",
            f"The reference data comprise ABV and {len(COMPOUNDS)} compounds measured by {STUDY['method']} in {len(STUDY['samples'])} craft beers.",
            "The study anonymized commercial brands. The numbers are the paper's sample IDs.",
            "Concentrations and detection thresholds estimate the aroma families. Hop terpenes are outside this 11-compound panel.",
            "Aroma fit between the base and reference beer requires independent blind validation.", "",
            "Manual input without trials shows a model estimate. The concentration limits bound the search; sensory and process feasibility require trials.",
            "Treatment selection uses jointly applied conditions and paired blind sensory results from at least three independent batches.",
            "Each batch must pass the sensory and ABV checks. Both ends of the detection-threshold range are also compared.",
            "The two threshold scenarios show sensitivity. Prediction intervals and consumer response require separate validation.",
            "",
            "Piornos et al. assessed nonalcoholic beer aromas using recombination and omission tests.",
            "https://doi.org/10.1021/acs.jafc.0c03902",
            "Saison et al. observed interactions and masking among beer aroma compounds.",
            "https://doi.org/10.1016/j.foodchem.2008.10.078",
        ])

    def save(self):
        if self.result is None or self.input_snapshot()!=self.snapshot:
            messagebox.showinfo("Save Results","Select Apply before saving the current input.",parent=self)
            return
        name=datetime.now().strftime(f"{APP} %Y%m%d-%H%M%S.json")
        path=filedialog.asksaveasfilename(parent=self,title="Save Results",initialfile=name,defaultextension=".json",filetypes=[("JSON","*.json")])
        if not path:
            return
        chosen=self.target()
        obj=dict(self.result,selected_target=chosen["id"] if chosen else None,
                 correction=self.current_plan,modeled_correction=self.current_projection)
        try:
            Path(path).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
        except (OSError,ValueError) as exc:
            messagebox.showerror("Save Results",str(exc),parent=self)


def prepare(root):
    root.title(APP)
    root.geometry(f"{min(1060,root.winfo_screenwidth()-45)}x{min(710,root.winfo_screenheight()-85)}+20+20")
    root.minsize(880,610)
    root.configure(bg="#fbfcfd")
    style=ttk.Style(root)
    style.theme_use("clam")
    style.configure("Grid.TFrame",background="#fbfcfd")
    style.configure("Grid.TLabel",background="#fbfcfd",foreground="#142f31",font=("Segoe UI",10))
    style.configure("Grid.Muted.TLabel",background="#fbfcfd",foreground="#435b60",font=("Segoe UI",9))
    style.configure("Grid.Title.TLabel",background="#fbfcfd",foreground="#153e3b",font=("Segoe UI",20,"bold"))
    style.configure("Grid.Heading.TLabel",background="#fbfcfd",foreground="#173c3b",font=("Segoe UI",15,"bold"))
    style.configure("Grid.Score.TLabel",background="#fbfcfd",foreground="#08716a",font=("Segoe UI",19,"bold"))
    style.configure("Grid.Field.TLabel",background="#fbfcfd",foreground="#1e3539",font=("Segoe UI",10))
    style.configure("TButton",padding=(8,5),font=("Segoe UI",9),background="#edf4f3",foreground="#153e3b")
    style.map("TButton",background=[("active","#dcece9")])
    style.configure("Grid.Action.TButton",background="#08716a",foreground="#fff",bordercolor="#08716a",padding=(15,7))
    style.map("Grid.Action.TButton",background=[("active","#075e59")],foreground=[("active","#fff")])
    style.configure("Grid.Treeview",font=("Segoe UI",10),rowheight=23,background="white",fieldbackground="white")
    style.configure("Compact.Grid.Treeview",font=("Segoe UI",9),rowheight=19)
    style.configure("Grid.Treeview.Heading",font=("Segoe UI",9,"bold"),background="#e9f0f0",foreground="#2a4a4c")
    style.map("Grid.Treeview",background=[("selected","#d5eeeb")],foreground=[("selected","#103d3c")])


def launch():
    set_dpi_awareness()
    root=tk.Tk()
    prepare(root)
    GridApp(root)
    root.mainloop()
