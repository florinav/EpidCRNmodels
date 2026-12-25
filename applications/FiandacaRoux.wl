(* ::Package:: *)

ClearAll["Global`*"];
SetDirectory[NotebookDirectory[]];
SetOptions[$FrontEndSession, NotebookAutoSave -> True];
NotebookSave[];
AppendTo[$Path, FileNameJoin[{$HomeDirectory, "EpidCRNmodels"}]];
<<EpidCRN`;

(* Fiandaca-Pere-Bonhomme-Chaves-Roux extended TRAIL receptor model, npj Syst
   Biol Appl 2026, equations (2); parameters and initial data from their
   Table 1, separating lines from their Table 2, threshold from their (18).
   Rates are rational (receptor cooperativity, saturated C8 degradation), so
   ODE2RNp/NGMRN do not apply: this file is the numerical companion of the
   symbolic network in trail.wl. *)

var = {t, r, z0, z1, z2, z3, pc, fl, c8, y};
prF[ex_] := ex /. {t -> T, r -> R, z0 -> Subscript[Z, 0], z1 -> Subscript[Z, 1],
  z2 -> Subscript[Z, 2], z3 -> Subscript[Z, 3], pc -> "pC8", fl -> "FLIP",
  c8 -> "C8", y -> "FRET"};

k1h = 3328/100; k2h = 11948/100; k3h = 2605/100; k4h = 497/100; k5h = 44/10000;
aR = 505/10; aC8 = 849/100; a2 = 3/10000; a0 = 562; a1 = 2195/1000; kdeg = 1150;
kone = 7.3*^-3;                           (* min^-1, time scale t = that/kone *)
r0 = 32000; pc0 = 150000; c80 = 30; fl0 = 10000;
doses = {750, 1500, 3000};                (* 25, 50, 100 ng/ml *)

bind[rr_] := rr^3/(aR + rr^3);
RHS[{tt_, rr_, Z0_, Z1_, Z2_, Z3_, pp_, ff_, cc_, yy_}] := {
  -tt*bind[rr] + k1h*Z0,
  -3*tt*bind[rr] + 3*k1h*Z0,
  tt*bind[rr] - k1h*Z0 - k5h*Z0*ff^3 + k3h*k5h*Z3 - k4h*Z0*pp^2 + k2h*k4h*Z1 + a0*Z1,
  k4h*Z0*pp^2 - k2h*k4h*Z1 - k4h*Z1*ff + k2h*k4h*Z2 - a0*Z1,
  k4h*Z1*ff - k2h*k4h*Z2 - a1*Z2,
  k5h*Z0*ff^3 - k3h*k5h*Z3,
  -2*k4h*Z0*pp^2 + 2*k2h*k4h*Z1,
  -3*k5h*Z0*ff^3 + 3*k3h*k5h*Z3 - k4h*Z1*ff + k2h*k4h*Z2,
  a0*Z1 + a1*Z2 - kdeg*cc/(aC8 + cc) - a2*cc,
  a2*cc};

(* one trajectory; tmax in dimensionless time, 1 unit = 1/kone = 137 min.
   Lowercase dependent names: C, D, E, I, K, N, O, T are System` symbols. *)
run[dose_, p0_: pc0, f0_: fl0, tmax_: 5] := Module[{u, sol},
  u = Through[{xt, xr, y0, y1, y2, y3, xp, xf, xc, xy}[s]];
  sol = NDSolve[{Thread[D[u, s] == RHS[u]],
      Thread[(u /. s -> 0) == {dose, r0, 0, 0, 0, 0, p0, f0, c80, 0}]},
     {xt, xr, y0, y1, y2, y3, xp, xf, xc, xy}, {s, 0, tmax},
     Method -> "StiffnessSwitching", WorkingPrecision -> 28,
     AccuracyGoal -> 14, PrecisionGoal -> 14, MaxSteps -> 10^7];
  First[sol]];

grid = Range[0, 5, 1/500];
peak[so_, fn_] := Max[fn[#] /. so & /@ grid];
sols = run /@ doses;
c8max = Table[Max[(xc[#] /. so) & /@ grid], {so, sols}];
fret8h = Table[(xy[3.504] /. so), {so, sols}];          (* 8 h = 480 min *)
slope = Table[Max[(a2*xc[#] /. so) & /@ grid], {so, sols}];

(* their equation (18): theoretical maximal caspase-8 level *)
c8th[dose_, p0_, f0_] := (a0/(k4h*f0) + a1/(a1 + k2h*k4h))*
   (k4h*p0^2/(k5h*f0^3 + k4h*p0^2))*(4*aC8/kdeg)*dose;

(* their Table 2, line in the (pC8(0),FLIP(0)) projection *)
sepline[dose_, p0_] := (5.2*^-5*dose - 0.025)*p0 + 1*^4;

(* test of their Table 2 line: is it a level set of the maximal FRET slope?
   sigma = max_t a2*C8(t), the quantity their classification thresholds. *)
sig[dose_, p0_, f0_] := Module[{so}, so = run[dose, p0, f0];
   Max[(a2*xc[#] /. so) & /@ grid]];
onLine = Table[sig[d, pc0, sepline[d, pc0]], {d, doses}];
offLo = Table[sig[d, pc0, sepline[d, pc0]/2], {d, doses}];
offHi = Table[sig[d, pc0, 2*sepline[d, pc0]], {d, doses}];

fig = Plot[Evaluate[Table[(xc[kone*60*s/1] /. so), {so, sols}]], {s, 0, 10},
   PlotRange -> All, Frame -> True, Axes -> False, ImageSize -> 380,
   AspectRatio -> 0.7, FrameLabel -> {"time (h)", "active caspase 8 (molecules)"},
   PlotStyle -> {Blue, Darker[Green], Red},
   PlotLegends -> Placed[LineLegend[{"25", "50", "100"},
      LegendLabel -> "TRAIL (ng/ml)"], {0.28, 0.72}]];
Export["FiandacaDose.pdf", fig];

Print[Column[{
  Row[{"doses (molecules)             : ", doses}],
  Row[{"simulated max C8              : ", NumberForm[N@c8max, 4]}],
  Row[{"theoretical C8max, eq (18)    : ", NumberForm[N@(c8th[#, pc0, fl0] & /@ doses), 4]}],
  Row[{"FRET at 8 h                   : ", NumberForm[fret8h, 4]}],
  Row[{"max FRET slope                : ", NumberForm[N@slope, 4]}],
  Row[{"separating FLIP0 at pC80=1.5e5: ", NumberForm[N@(sepline[#, pc0] & /@ doses), 4]}],
  Row[{"sigma ON their line           : ", NumberForm[N@onLine, 3]}],
  Row[{"sigma at half that FLIP0      : ", NumberForm[N@offLo, 3]}],
  Row[{"sigma at twice that FLIP0     : ", NumberForm[N@offHi, 3]}]}]];
