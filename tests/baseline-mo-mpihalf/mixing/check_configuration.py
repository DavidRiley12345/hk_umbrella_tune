import csv
import json
import math
import os
from pathlib import Path
import re
import ROOT

os.sched_setaffinity(0, {16})
BASE = Path(__file__).resolve().parent
ROOT.gROOT.SetBatch(True)
with (BASE / "results/job_metrics.csv").open() as stream:
    metrics = {(int(r["window"]), int(r["job"])): r for r in csv.DictReader(stream)
               if r["parameter"] == "delta_cp"}


def setting(text, name):
    matches = re.findall(r"(?m)^\s*" + re.escape(name) + r":\s*(.+)$", text)
    if len(matches) != 1:
        raise RuntimeError(f"Expected one embedded setting {name}: {matches}")
    return matches[0]


results = []
for w in [17, 30, 45]:
    file = ROOT.TFile.Open(str(BASE / "diagnostics" / f"window_{w:03d}_job_0.root"))
    if not file or file.IsZombie():
        raise RuntimeError("Missing embedded configuration")
    config = "\n".join(str(line.GetString()) for line in file.Get("MaCh3_Config").GetListOfLines())
    covariance = "\n".join(str(line.GetString()) for line in file.Get("CovarianceFolder/Config_xsec_cov").GetListOfLines())
    names = re.findall(r"FancyName:\s*(\S+)", covariance)
    index = names.index("delta_cp")
    matrix = file.Get("CovarianceFolder/xsec_cov")
    error = math.sqrt(matrix[index][index])
    recorded = {key: setting(config, key) for key in
                ["UmbrellaMean", "UmbrellaWidth", "UmbrellaAdjustStepScale",
                 "UmbrellaStepScaleFactor", "XsecStepScale", "OscStepScale",
                 "UseOsc", "FittingAlgorithm"]}
    adaption = re.findall(r"DoAdaption:\s*(\S+)", config)
    if not adaption or any(value.lower() != "false" for value in adaption):
        raise RuntimeError("Unexpected adaptive production run")
    if recorded["UmbrellaAdjustStepScale"].lower() != "true" or recorded["UseOsc"].lower() != "false":
        raise RuntimeError("Unexpected proposal configuration")
    nominal = (float(recorded["UmbrellaWidth"]) * float(recorded["UmbrellaStepScaleFactor"])
               / (2*math.pi) * error * float(recorded["XsecStepScale"]))
    r = metrics[w, 0]
    observed = float(r["rms_jump_over_sd"])*float(r["sd"])/math.sqrt(float(r["state_change_fraction"]))
    results.append(dict(window=w, job=0, settings=recorded,
                        all_adaptation_disabled=True, dcp_covariance_sigma=error,
                        nominal_dcp_proposal_sigma_rad=nominal,
                        observed_rms_dcp_jump_given_state_change_rad=observed))
    file.Close()

output = dict(
    interpretation="Nominal sigma inferred using the current source's adjustment formula and embedded production settings/matrix; proposal values are not stored directly. Observed jumps are acceptance-selected.",
    source="MulticanonicalMCMCHandler::AdjustUmbrellaStepScale sets individual scale width*factor/(2*pi). ParameterHandlerBase::ProposeStep multiplies correlated throw by global and individual scales.",
    examples=results)
(BASE / "results/proposal_configuration.json").write_text(json.dumps(output, indent=2))
print(json.dumps(output, indent=2))
