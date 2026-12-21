"""Per-call timing of FlashMD stepper vs PET-MAD-S energy+forces on the 384-atom water box,
under different TorchScript executor settings. Usage: python profile_step.py STATE.npz MODE
MODE: default | noopt (torch.jit.optimized_execution(False)) | noprof (profiling executor off)"""
import sys, time, os, numpy as np, torch, ase, contextlib
import flashmd  # sets fusion strategy
from metatomic.torch import load_atomistic_model, ModelEvaluationOptions, ModelOutput, System
from metatensor.torch import Labels, TensorBlock, TensorMap
import vesin.metatomic
from flashmd.stepper import FlashMDStepper

st = np.load(sys.argv[1]); mode = sys.argv[2] if len(sys.argv) > 2 else "default"
M = "/scratch1/skoranne/flashmd_runs/models"
dev = torch.device("cuda")
if mode == "noprof":
    torch._C._jit_set_profiling_executor(False)
ctx = torch.jit.optimized_execution(False) if mode == "noopt" else contextlib.nullcontext()
q = torch.tensor(st["q"].reshape(-1, 3) * 0.52917721, dtype=torch.float32, device=dev)
names = str(st["symbols"]); Z = torch.tensor([8 if c == "O" else 1 for c in names], dtype=torch.int32, device=dev)
cell = torch.tensor(np.asarray(st["cell"]) * 0.52917721, dtype=torch.float32, device=dev)
m = torch.tensor([15.999 if c == "O" else 1.008 for c in names], dtype=torch.float32, device=dev)
n = len(names)
p = torch.randn(n, 3, device=dev) * torch.sqrt(m[:, None] * 0.0258) / 10.18
samples = Labels(["system", "atom"], torch.stack([torch.zeros(n, dtype=torch.int32), torch.arange(n, dtype=torch.int32)], 1).to(dev))
def mk(q, p):
    s = System(Z, q, cell, torch.ones(3, dtype=torch.bool, device=dev))
    s.add_data("momenta", TensorMap(Labels.single().to(dev), [TensorBlock(p.unsqueeze(-1), samples, [Labels("xyz", torch.tensor([[0], [1], [2]], device=dev))], Labels.single().to(dev))]))
    s.add_data("masses", TensorMap(Labels.single().to(dev), [TensorBlock(m.unsqueeze(-1), samples, [], Labels.single().to(dev))]))
    return s
with ctx:
    for tau in [4, 32]:
        stp = FlashMDStepper(load_atomistic_model(f"{M}/flashmd_{tau}fs.pt"), dev)
        ts = []
        s = mk(q.clone(), p.clone())
        for i in range(40):
            torch.cuda.synchronize(); t0 = time.time()
            s = stp.step(s)
            torch.cuda.synchronize(); ts.append(time.time() - t0)
        print(f"{mode} flashmd {tau}fs ms/step: first {ts[0]*1e3:.0f}, median(last20) {np.median(ts[20:])*1e3:.1f}", flush=True)
        # forward only
        nl = vesin.metatomic.neighbor_lists_for_model("angstrom", stp.model)
        s2 = mk(q.clone(), p.clone()); t0 = time.time()
        for c in nl: c._nl.algorithm = "cell_list"; c.add_neighbor_list(s2)
        torch.cuda.synchronize(); tnl = time.time() - t0
        tf = []
        for i in range(20):
            torch.cuda.synchronize(); t0 = time.time()
            stp.model([s2], stp.evaluation_options, check_consistency=False)
            torch.cuda.synchronize(); tf.append(time.time() - t0)
        print(f"{mode}   NL {tnl*1e3:.1f} ms, model forward median {np.median(tf[5:])*1e3:.1f} ms", flush=True)
        del stp
    mlip = load_atomistic_model(f"{M}/pet-mad-s-v1.5.pt").to(dev)
    opts = ModelEvaluationOptions(length_unit="Angstrom", outputs={"energy": ModelOutput(per_atom=False)})
    nl = vesin.metatomic.neighbor_lists_for_model("angstrom", mlip)
    tf = []
    for i in range(30):
        qq = q.clone().requires_grad_(True); s2 = mk(qq, p)
        for c in nl: c.add_neighbor_list(s2)
        torch.cuda.synchronize(); t0 = time.time()
        e = mlip([s2], opts, check_consistency=False)["energy"].block().values.sum()
        f = torch.autograd.grad(e, qq)[0]
        torch.cuda.synchronize(); tf.append(time.time() - t0)
    print(f"{mode} PET-MAD-S energy+forces median {np.median(tf[10:])*1e3:.1f} ms", flush=True)
