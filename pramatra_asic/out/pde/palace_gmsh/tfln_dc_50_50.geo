// Shared Gmsh OpenCASCADE Geometry for PALOMAR MZI PDE 50:50 TFLN Directional Coupler
// Units: micrometers (um); exact match to palomar_mzi_pde_4x4.gds & MetaFD/MEEP/NGSolve/DOLFINx
SetFactory("OpenCASCADE");
w = 0.6000; gap = 0.3000; d0 = 1.3000; d1 = 0.4500; Ls = 12.0000; L50 = 2.2020; lead = 1.8000;
Lx = 6.4000; Ly = 29.8020; eps_core = 4.571044; eps_clad = 2.085136;
Rectangle(1) = {-Lx/2, 0, 0, Lx, Ly};
Rectangle(2) = {-d1 - w/2, lead + Ls, 0, w, L50};
Rectangle(3) = { d1 - w/2, lead + Ls, 0, w, L50};
Physical Surface("cladding", 1) = {1};
Physical Surface("tfln_core", 2) = {2, 3};
Mesh.CharacteristicLengthMax = 0.12;
