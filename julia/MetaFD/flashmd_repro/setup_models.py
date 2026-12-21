"""Download released FlashMD (pet-mad-s-v1.5) models + the PET-MAD-S v1.5 MLIP from
huggingface.co/lab-cosmo/flashmd, export them with metatrain, save TorchScript .pt files,
and check that torch runs on the GPU.  Usage: python setup_models.py MODELDIR"""
import sys, os, json, torch
from flashmd import get_pretrained

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
info = {"torch": torch.__version__, "cuda": torch.version.cuda,
        "cuda_available": torch.cuda.is_available()}
if torch.cuda.is_available():
    info["device"] = torch.cuda.get_device_name(0)
    info["capability"] = torch.cuda.get_device_capability(0)
    a = torch.randn(2048, 2048, device="cuda")
    info["matmul_ok"] = float((a @ a).sum().item()) == float((a @ a).sum().item())
for tau in [2, 4, 8, 16, 32]:
    mlip, fm = get_pretrained("pet-mad-s-v1.5", tau)
    fm.save(os.path.join(out, f"flashmd_{tau}fs.pt"))
    info[f"flashmd_{tau}fs_dtype"] = fm.capabilities().dtype
    info[f"flashmd_{tau}fs_timestep"] = float(fm.module.timestep)
    info[f"flashmd_{tau}fs_params"] = sum(p.numel() for p in fm.parameters())
mlip.save(os.path.join(out, "pet-mad-s-v1.5.pt"))
info["mlip_params"] = sum(p.numel() for p in mlip.parameters())
info["mlip_dtype"] = mlip.capabilities().dtype
info["mlip_outputs"] = list(mlip.capabilities().outputs.keys())
print(json.dumps(info, indent=1))
json.dump(info, open(os.path.join(out, "models_info.json"), "w"), indent=1)
