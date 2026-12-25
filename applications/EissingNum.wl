(* ::Package:: *)

ClearAll["Global`*"];
SetDirectory[NotebookDirectory[]];
SetOptions[$FrontEndSession, NotebookAutoSave -> True];
NotebookSave[];
AppendTo[$Path, FileNameJoin[{$HomeDirectory, "EpidCRNmodels"}]];
<<EpidCRN`;

(* Eissing-Conzelmann-Gilles-Allgower-Bullinger-Scheurich extended caspase
   model, JBC 279 (2004) 36892, with the BAR complex.  Rate numbering is the
   one of Ei.tex / ADLS11 (k1..k19); values are Eissing's Table I, converted
   from their own k1..k13 and k-1..k-13 as follows:
     k4 = kE(-3),  k5 = kE7,  k6 = kE4,  k7 = kE6,  k8 = kE11, k9 = kE(-11),
     k10 = kE13,   k11 = kE(-8), k12 = kE8, k13 = kE(-12), k14 = kE12,
     k15 = kE(-9), k16 = kE9, k17 = kE(-10), k18 = kE10, k19 = kE5.
   Check: the life state k15/k16, k17/k18, k11/k12, k13/k14 reproduces their
   measured 130000, 21000, 40000, 40000 molecules per cell.
   Units: molecules/cell and minutes. *)

var = {c8, c8a, c3, c3a, iap, bar, z3, z8};
prF[ex_] := ex /. {c8 -> Subscript["C", 8], c8a -> Subsuperscript["C", 8, "*"],
   c3 -> Subscript["C", 3], c3a -> Subsuperscript["C", 3, "*"],
   iap -> "IAP", bar -> "BAR", z3 -> Subscript[Z, 3], z8 -> Subscript[Z, 8]};

pars = {k1 -> 5.8*^-5, k2 -> 1.*^-5, k3 -> 5.*^-4, k4 -> 0.21, k5 -> 1.73*^-2,
   k6 -> 3.*^-4, k7 -> 5.8*^-3, k8 -> 5.*^-4, k9 -> 0.21, k10 -> 1.16*^-2,
   k11 -> 464., k12 -> 1.16*^-2, k13 -> 40., k14 -> 1.*^-3, k15 -> 507.,
   k16 -> 3.9*^-3, k17 -> 81.9, k18 -> 3.9*^-3, k19 -> 5.8*^-3};

RHS = {-k2*c8*c3a + k15 - k16*c8,
   k2*c8*c3a - k8*c8a*bar + k9*z8 - k19*c8a,
   -k1*c8a*c3 + k17 - k18*c3,
   k1*c8a*c3 - k3*c3a*iap + k4*z3 - k7*c3a,
   -k3*c3a*iap + k4*z3 - k6*c3a*iap + k11 - k12*iap,
   -k8*c8a*bar + k9*z8 + k13 - k14*bar,
   k3*c3a*iap - (k4 + k5)*z3,
   k8*c8a*bar - (k9 + k10)*z8};

life = {k15/k16, 0, k17/k18, 0, k11/k12, k13/k14, 0, 0} /. pars;
eqs = NSolve[Thread[(RHS /. pars) == 0], var, Reals];
pos = Select[var /. eqs, Min[#] >= -1.*^-6 &];
spec[pt_] := Max[Re[Eigenvalues[D[RHS, {var}] /. pars /. Thread[var -> pt]]]];

(* bistability: start at the life state with an initial C8* pulse of size u *)
traj[u_?NumericQ, tmax_: 6000] := Module[{u0, fns, sol},
  fns = Through[{f1, f2, f3, f4, f5, f6, f7, f8}[s]];
  u0 = life; u0[[2]] = u;
  sol = NDSolve[{Thread[D[fns, s] == (RHS /. pars /. Thread[var -> fns])],
     Thread[(fns /. s -> 0) == u0]}, {f1, f2, f3, f4, f5, f6, f7, f8},
    {s, 0, tmax}, Method -> "StiffnessSwitching", MaxSteps -> 10^6];
  First[sol]];
final[u_?NumericQ] := f4[6000] /. traj[u];            (* terminal active caspase 3 *)
(* separatrix: smallest initial C8* pulse that commits the cell to apoptosis *)
sepa[lo_, hi_] := Module[{a = lo, b = hi, m},
   Do[m = (a + b)/2; If[final[m] > 1000, b = m, a = m], {16}]; (a + b)/2];
ustar = sepa[10., 5000.];

fig = LogPlot[Evaluate[Table[f4[s] /. traj[u], {u, {20, 100, 400, 1600, 6400}}]],
   {s, 0, 6000}, PlotRange -> {{0, 6000}, {1.*^-2, 1.*^4}},
   Frame -> True, Axes -> False, ImageSize -> 380, AspectRatio -> 0.7,
   FrameLabel -> {"time (min)", "active caspase 3 (molecules/cell)"},
   PlotStyle -> {Blue, Darker[Cyan], Black, Darker[Orange], Red},
   PlotLegends -> Placed[LineLegend[{"20", "100", "400", "1600", "6400"},
      LegendLabel -> Style["\!\(\*SubsuperscriptBox[\(C\), \(8\), \(*\)]\)(0)",
        Italic]], {0.83, 0.33}]];
Export["EissingBistability.pdf", fig];

Print[Column[{
  Row[{"life state (C8,C3,IAP,BAR)   : ", NumberForm[life[[{1, 3, 5, 6}]], 6]}],
  Row[{"its spectral abscissa        : ", NumberForm[spec[life], 4]}],
  Row[{"nonnegative equilibria       : ", Length[pos]}],
  Row[{"their C3* and abscissa       : ",
    NumberForm[{#[[4]], spec[#]} & /@ pos, 4]}],
  Row[{"C3* at t=6000 min, pulse 10  : ", NumberForm[final[10], 4]}],
  Row[{"C3* at t=6000 min, pulse 5000: ", NumberForm[final[5000], 4]}],
  Row[{"separatrix C8*(0)            : ", NumberForm[ustar, 4]}]}]];
