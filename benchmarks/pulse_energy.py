"""Cross-repository pulse train to an isothermal film and bath."""
import argparse
import json
from math import exp, pi
from pathlib import Path
import subprocess

import numpy as np
from os_physics import solve
from os_physics.photonics import with_pulse

REV = "8ffd619966f343b75bb95bbc871811e800daa81c"


def optical(task, lossy):
    layers = []
    for j,(n,k,h) in enumerate(((1.5,.04,140),(1.7,.02,90))):
        k = k if lossy else 0
        index = dict(source=f"synthetic layer {j}",samples=[[500,n,k],[700,n,k]])
        keys = dict(n=index) if task == "pulse" else dict(n_u=index,n_v=index,axis_deg=25)
        layers.append(dict(thickness_nm=h,**keys))
    bins = [[.001*exp(-(j-40)**2/72),0] for j in range(81)]
    if task == "polarpulse":
        bins = [[a,[0,0]] for a in bins]
    stack = dict(layers=layers,substrate_n=1.3)
    if task == "pulse":
        stack.update(polarization="p",angle_deg=0)
    return dict(task=task,solver="anisotropic",stack=stack,
                omega0_rad_fs=2*pi*299.792458/600,domega_rad_fs=.001,amplitudes=bins)


def run(repo, task, lossy):
    calc = json.loads(subprocess.check_output(
        ["node",repo/"os_photonics/cli.cjs"],input=json.dumps(optical(task,lossy)),text=True))
    c,g,width = .002,.004,.003
    times = [0,.2,.7,1.7]
    counts = [200000,250000,0]
    model = with_pulse(dict(kind="thermal",power_W=[0],convection=[[0,g,300]],
                            times_s=times,capacity_J_K=[c],initial_K=[300],integrator="exponential"),
                       calc,width_m=width,counts=counts,layer_nodes=[0,0],
                       source="JunLin615/os-photonics@"+REV,tolerance_J_m=1e-17)
    r = solve(model)
    energy = calc["result"]["absorbed_J_m"]*width
    history = [300.]
    for count,dt,audit in zip(counts,np.diff(times),r["intervals"]):
        equilibrium = 300+count*energy/(dt*g)
        history.append(equilibrium+(history[-1]-equilibrium)*exp(-dt*g/c))
        np.testing.assert_allclose(audit["input_J"],count*energy,atol=1e-15,rtol=1e-12)
        np.testing.assert_allclose(audit["imbalance_J"],0,atol=1e-15)
    np.testing.assert_allclose(np.ravel(r["history_K"]),history,atol=1e-11,rtol=0)
    if not lossy:
        np.testing.assert_allclose(history,300,atol=1e-11,rtol=0)
    return model,dict(task=task,lossy=lossy,layer_J_m=calc["result"]["layer_J_m"],
                      power_W=model["extra_power_W"],history_K=r["history_K"],
                      warnings=calc["result"].get("warnings",[]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo",type=Path)
    parser.add_argument("--emit",action="store_true")
    args = parser.parse_args()
    if (subprocess.check_output(["git","-C",args.repo,"rev-parse","HEAD"],text=True).strip()!=REV
            or subprocess.check_output(["git","-C",args.repo,"status","--porcelain","--","os_photonics"])):
        parser.error("use clean Photonics "+REV)
    for lossy in (True,False):
        model,polar = run(args.repo,"polarpulse",lossy)
        _,scalar = run(args.repo,"pulse",lossy)
        np.testing.assert_allclose(polar["layer_J_m"],scalar["layer_J_m"],atol=1e-17,rtol=0)
        if args.emit:
            print(json.dumps(model))
            break
        print(json.dumps(polar))
