(* ::Package:: *)

ClearAll["Global`*"];
SetDirectory[NotebookDirectory[]];
SetOptions[$FrontEndSession, NotebookAutoSave -> True];
NotebookSave[];
AppendTo[$Path, FileNameJoin[{$HomeDirectory, "EpidCRNmodels"}]];
<<EpidCRN`;

(* trail.wl -- Fiandaca's ten-species TRAIL receptor apoptosis network.
   Structural part of the inventory calculus: inventory and conservation
   cones, inventory dimension signature of the minimal siphons, canonical
   reaction partition, first-order branching approximation on each siphon
   face with its lineage bounds, transverse Jacobians and killed lineage
   generators.  Every printed block carries the published value as its
   regression target, and the file ends with a PASS/FAIL summary.
   Species are lowercase Mathematica symbols; prF is the translation to
   the notation of the paper.  Species order: t,r,z0,z1,z2,z3,p,f,c,y. *)

var = {t, r, z0, z1, z2, z3, p, f, c, y};
spn = SymbolName /@ var;

prF[ex_] := ex /. {
  t -> T, r -> R, p -> P, f -> F, c -> C, y -> Y,
  z0 -> Subscript[Z, 0], z1 -> Subscript[Z, 1],
  z2 -> Subscript[Z, 2], z3 -> Subscript[Z, 3],
  k1 -> Subscript[K, 1], kb1 -> Subscript[OverBar[K], 1],
  k2 -> Subscript[K, 2], kb2 -> Subscript[OverBar[K], 2],
  k3 -> Subscript[K, 3], kb3 -> Subscript[OverBar[K], 3],
  k4 -> Subscript[K, 4], kb4 -> Subscript[OverBar[K], 4],
  a0 -> Subscript[\[Alpha], 0], a1 -> Subscript[\[Alpha], 1],
  a2 -> Subscript[\[Alpha], 2], kdeg -> Subscript[K, "deg"],
  ar -> Subscript[\[Alpha], R], ac -> Subscript[a, C]};

(* same translation for a species name returned as a string *)
prS[s_String] := prF[ToExpression[s]];

RN = {"t" + 3*"r" -> "z0", "z0" -> "t" + 3*"r",
      "z0" + 2*"p" -> "z1", "z1" -> "z0" + 2*"p",
      "z1" + "f" -> "z2", "z2" -> "z1" + "f",
      "z0" + 3*"f" -> "z3", "z3" -> "z0" + 3*"f",
      "z1" -> "z0" + "c", "z2" -> "c",
      "c" -> 0, "c" -> "y"};

rts = {k1*t*r^3/(ar + r^3), kb1*z0,
       k2*z0*p^2, kb2*z1,
       k4*z1*f, kb4*z2,
       k3*z0*f^3, kb3*z3,
       a0*z1, a1*z2,
       kdeg*c/(ac + c), a2*c};

pars = {k1 -> 1, kb1 -> 1, k2 -> 1, kb2 -> 1, k3 -> 1, kb3 -> 1,
        k4 -> 1, kb4 -> 1, a0 -> 1, a1 -> 1, a2 -> 1, kdeg -> 1,
        ar -> 1, ac -> 1};

(* ---- stoichiometry, reordered to the species order of the paper ------ *)
{spe, alpE, betE, gamE} = extMat[RN][[1 ;; 4]];
perm = Flatten[Position[spe, #] & /@ spn];
alp = alpE[[perm]]; bet = betE[[perm]]; gam = gamE[[perm]];
RHS = gam . rts;
chk[RHS];                                   (* reserved-name check *)
nsp = Length[var]; nre = Length[RN];
core = gam[[1 ;; 8, 1 ;; 10]];              (* G of Theorem TRAILcone *)

(* ---- the two cones and the conservation cone ------------------------- *)
(* invRays (Core.wl) returns the extreme rays of {w >= 0 : w.gam <= 0},
   and with a second argument the supported cone of a species subset. *)
rayFull = invRays[gam];
rayCore = invRays[core];
consRays = Select[rayFull, AllTrue[# . gam, # === 0 &] &];

(* ---- minimal siphons and the inventory dimension signature ----------- *)
{mSi, nonm} = minSiph[var, RN];
sipStr = Map[If[StringQ[#], #, ToString[#]] &, mSi, {2}];
sipIdx = Table[Flatten[Position[spn, #] & /@ s], {s, sipStr}];
sigDim = Table[MatrixRank[invRays[gam, s]], {s, sipIdx}];

(* ---- canonical reaction partition ------------------------------------ *)
R1 = Select[Range[nre], Function[j, AnyTrue[rayFull, (# . gam)[[j]] < 0 &]]];
R0 = Complement[Range[nre], R1];

(* ---- signed conservation laws of the core ---------------------------- *)
sigCons = NullSpace[Transpose[core]];

Print[Column[{
  Row[{"species ", prF[var], "   reactions ", nre}],
  Row[{"rank Gamma = ", MatrixRank[gam], " (expected 8);   rank G = ",
       MatrixRank[core], " (expected 6)"}],
  Row[{"extreme rays of C_inv(Gamma): ", Length[rayFull], " (expected 6)"}],
  Row[{"extreme rays of C_inv(G):     ", Length[rayCore], " (expected 4)"}],
  Row[{"rays of C_cons: ", Length[consRays], " (expected 0)"}],
  Row[{"minimal siphons: ", Length[mSi], " (expected 4)  ",
       Map[prS, sipStr, {2}]}],
  Row[{"inventory dimension signature: ", sigDim, " (expected {1,1,1,1})"}],
  Row[{"canonical partition R0 = ", R0, "  R1 = ", R1,
       "  (expected {1,...,8} and {9,10,11,12})"}],
  Row[{"independent signed core conservation laws: ", Length[sigCons],
       " (expected 2)"}],
  Row[{"C_inv(Gamma) rays, rows in species order: ", MatrixForm[rayFull]}],
  Row[{"C_inv(G) rays: ", MatrixForm[rayCore]}],
  Row[{"core nullspace: ", MatrixForm[sigCons]}]}]];

(* ===================================================================== *)
(* First-order branching approximation on a siphon face, and its lineage *)
(* bounds.  Regression targets: Proposition "LDfirstOrderBounded" and    *)
(* Example "TRAILlineage".                                               *)
(* ===================================================================== *)

(* Active reactions of the frozen network on the face sip==0: those whose
   reactant multiset restricted to sip is a single molecule e_i.  A rate
   of higher order in the siphon species vanishes under dilution, so
   T+3R -> Z0 survives on Sigma_T but not on Sigma_R.  Returns pairs
   {i, b} with b the product vector restricted to sip. *)
firstOrd[sip_] := Table[
  Module[{ar = alp[[sip, rr]], br = bet[[sip, rr]]},
   If[Total[ar] == 1 && Max[ar] == 1,
    {First[Flatten[Position[ar, 1]]], br}, Nothing]], {rr, nre}];

(* Frobenius blocks: strongly connected components of i -> j, j != i,
   whenever some active reaction with parent i has a product j. *)
froBlo[sip_] := Module[{fo = firstOrd[sip], k = Length[sip], ed},
  ed = DeleteDuplicates[Flatten[Table[
     Table[If[j =!= fx[[1]] && fx[[2, j]] > 0, fx[[1]] -> j, Nothing], {j, k}],
     {fx, fo}], 1]];
  ConnectedComponents[Graph[Range[k], ed]]];

(* Componentwise smallest inventory with w_i >= 1 of the frozen network. *)
lstInv[sip_] := Module[{fo = firstOrd[sip], k = Length[sip], w, cns, sol},
  w = Table[Unique["w"], {k}];
  cns = Join[Thread[w >= 1], Table[fx[[2]] . w <= w[[fx[[1]]]], {fx, fo}]];
  sol = Quiet[Minimize[{Total[w], cns}, w]];
  If[Head[sol] === Minimize || sol[[1]] === Infinity, $Failed, w /. sol[[2]]]];

(* Reachable lineage configurations from z00, cap guards an unbounded face. *)
reach[sip_, z00_, cap_: 400] := Module[
  {fo = firstOrd[sip], k = Length[sip], seen = {z00}, fr = {z00}, new},
  While[fr =!= {} && Length[seen] <= cap,
   new = DeleteDuplicates[Flatten[Table[
      Table[If[z[[fx[[1]]]] > 0, z + fx[[2]] - UnitVector[k, fx[[1]]], Nothing],
       {fx, fo}], {z, fr}], 1]];
   new = Complement[new, seen];
   seen = Join[seen, new]; fr = new];
  seen];

sipNam = Table[First[Select[{"t", "r", "p", "f"}, MemberQ[s, #] &]], {s, sipStr}];
lstW = lstInv /@ sipIdx;
maxLin = Max /@ lstW;
froB = froBlo /@ sipIdx;
(* lineage from each single-particle start, zero configuration included *)
reaSt = Table[
   Table[Length[reach[sipIdx[[q]], UnitVector[Length[sipIdx[[q]]], i]]],
    {i, Length[sipIdx[[q]]]}], {q, Length[sipIdx]}];

Print[Column[Join[
  {Row[{"first-order branching networks, siphons in the order ",
        prS /@ sipNam}]},
  Table[Column[{
    Row[{"--- Sigma_", prS[sipNam[[q]]], " = ", prS /@ sipStr[[q]]}],
    Row[{"   active frozen reactions {parent, products}: ", firstOrd[sipIdx[[q]]]}],
    Row[{"   least normalized inventory w* = ",
         Thread[(prS /@ sipStr[[q]]) -> lstW[[q]]]}],
    Row[{"   largest single-lineage population = ", maxLin[[q]]}],
    Row[{"   Frobenius blocks = ",
         Map[prS[sipStr[[q]][[#]]] &, froB[[q]], {2}]}],
    Row[{"   reachable configurations from each e_i = ", reaSt[[q]]}]}],
   {q, Length[sipIdx]}],
  {Row[{"largest single-lineage populations in the order T,R,P,F: ",
        maxLin[[Flatten[Position[sipNam, #] & /@ {"t", "r", "p", "f"}]]],
        "   (expected {1,3,2,3})"}],
   Row[{"expected least weights: q_T, 3q_R, q_P, q_F restricted to their siphons"}]}]]];

(* Condition 2 of the proposition: every replacement with more than one
   product leaves its parent Frobenius block; and sharpness of the bound,
   max total count reachable from e_i == w*_i. *)
cond2[sip_] := Module[{fo = firstOrd[sip], bl = froBlo[sip], blk},
  blk[i_] := First[Flatten[Position[bl, _?(MemberQ[#, i] &), {1}]]];
  AllTrue[Select[fo, Total[#[[2]]] > 1 &],
   Function[fx, AllTrue[Flatten[Position[fx[[2]], _?Positive]],
     blk[#] =!= blk[fx[[1]]] &]]]];

shrp = Table[
   Table[{Max[Total /@ reach[sipIdx[[q]], UnitVector[Length[sipIdx[[q]]], i]]],
     lstW[[q, i]]}, {i, Length[sipIdx[[q]]]}], {q, Length[sipIdx]}];

Print[Column[{
  Row[{"condition 2 (amplifying replacements leave their block): ",
       cond2 /@ sipIdx, "   (expected all True)"}],
  Row[{"sharpness {max total count from e_i, w*_i} per siphon ",
       prS /@ sipNam, ": ", shrp, "   (expected equal pairs)"}],
  Row[{"all pairs equal: ", AllTrue[Flatten[shrp, 1], #[[1]] == #[[2]] &]}]}]];

(* ===================================================================== *)
(* Transverse Jacobians, structural transverse matrices, and the killed  *)
(* lineage generators with their decay rates.  Regression targets:       *)
(* Lemma "facesTrans" and Definition "StructuralTransverse".             *)
(* ===================================================================== *)

onFace[sip_] := Thread[var[[sip]] -> 0];

(* active frozen reactions, with the reaction index kept: {r, i, b} *)
firstOrdR[sip_] := Table[
  Module[{ar = alp[[sip, rr]], br = bet[[sip, rr]]},
   If[Total[ar] == 1 && Max[ar] == 1,
    {rr, First[Flatten[Position[ar, 1]]], br}, Nothing]], {rr, nre}];

(* exact transverse Jacobian on the face *)
Jper[sip_] := Simplify[D[RHS[[sip]], {var[[sip]]}] /. onFace[sip]];

(* per-particle frozen rate of an active reaction *)
kap[sip_, fx_] := Simplify[D[rts[[fx[[1]]]], var[[sip[[fx[[2]]]]]]] /. onFace[sip]];

(* structural transverse matrix: every positive first-order derivative is
   replaced by 1, weighted by indicators of the residents it needs *)
ind = Table[Symbol["ind" <> ToString[i]], {i, nsp}];
Jhat[sip_] := Module[{k = Length[sip], m, res},
  m = ConstantArray[0, {k, k}];
  Do[res = Times @@ ind[[Select[Complement[Range[nsp], sip], alp[[#, fx[[1]]]] > 0 &]]];
   m[[All, fx[[2]]]] += res (fx[[3]] - UnitVector[k, fx[[2]]]),
   {fx, firstOrdR[sip]}];
  m];

(* killed lineage generator on the nonzero reachable configurations *)
linGen[sip_, i0_] := Module[
  {k = Length[sip], st, nz, pos, Q, tgt, rate},
  st = reach[sip, UnitVector[k, i0]];
  nz = Select[st, AnyTrue[#, # > 0 &] &];
  pos = AssociationThread[nz -> Range[Length[nz]]];
  Q = ConstantArray[0, {Length[nz], Length[nz]}];
  Do[Do[
    If[z[[fx[[2]]]] > 0,
     rate = kap[sip, fx] z[[fx[[2]]]];
     tgt = z + fx[[3]] - UnitVector[k, fx[[2]]];
     Q[[pos[z], pos[z]]] -= rate;
     If[KeyExistsQ[pos, tgt], Q[[pos[z], pos[tgt]]] += rate]],
    {fx, firstOrdR[sip]}], {z, nz}];
  {nz, Q}];

(* numeric evaluation: all rate constants and all resident levels at 1 *)
numAll[sip_] := Join[pars, Thread[Complement[var, var[[sip]]] -> 1]];
sAbs[m_, sub_] := Chop[Max[Re[Eigenvalues[N[m /. sub]]]], 10^-12];

jp = Jper /@ sipIdx;
jh = Jhat /@ sipIdx;
Print[Column[Join[
  {Row[{"transverse Jacobians, siphons in the order ", prS /@ sipNam}]},
  Table[Column[{
    Row[{"--- Sigma_", prS[sipNam[[q]]], ":  J_perp = ",
         MatrixForm[prF[jp[[q]]]]}],
    Row[{"    structural Jhat = ", MatrixForm[jh[[q]]],
         "   Det = ", Factor[Det[jh[[q]]]]}],
    Row[{"    s(J_perp) at all residents and rates = 1: ",
         sAbs[jp[[q]], numAll[sipIdx[[q]]]]}]}],
   {q, Length[sipIdx]}],
  {Row[{"expected: s=0 on F_P and F_R; s<0 on F_F iff Z1>0; ",
        "s<0 on F_T iff R,P,F>0"}],
   Row[{"expected determinants: Det Jhat_T = -ind(R)ind(P)ind(F), ",
        "Det Jhat_F = -ind(Z1), Det Jhat_P = Det Jhat_R = 0"}]}]]];

(* the two iff conditions *)
qT = First[Flatten[Position[sipNam, "t"]]];
qF = First[Flatten[Position[sipNam, "f"]]];
Print[Column[{
  Row[{"F_T with R,P,F>0: s = ", sAbs[jp[[qT]], numAll[sipIdx[[qT]]]],
       ";  with R=0: ", sAbs[jp[[qT]], Join[{r -> 0}, numAll[sipIdx[[qT]]]]],
       ";  with P=0: ", sAbs[jp[[qT]], Join[{p -> 0}, numAll[sipIdx[[qT]]]]],
       ";  with F=0: ", sAbs[jp[[qT]], Join[{f -> 0}, numAll[sipIdx[[qT]]]]]}],
  Row[{"F_F with Z1>0: ", sAbs[jp[[qF]], Join[{z1 -> 1}, numAll[sipIdx[[qF]]]]],
       ";  with Z1=0: ", sAbs[jp[[qF]], Join[{z1 -> 0}, numAll[sipIdx[[qF]]]]]}],
  Row[{"principal complex blocks, P deleted on F_P and R deleted on F_R: s = ",
       Table[Module[{sp = sipIdx[[q]], j},
         j = First[Flatten[Position[sipStr[[q]], sipNam[[q]]]]];
         sAbs[Delete[Transpose[Delete[Transpose[jp[[q]]], j]], j], numAll[sp]]],
        {q, Flatten[Position[sipNam, #] & /@ {"p", "r"}]}],
       "   (expected both < 0, Hurwitz)"}]}]];

(* killed lineage generators and their decay rates *)
Print[Column[Join[
  {Row[{"killed lineage generators, decay rate = -s(Q)"}]},
  Table[Module[{sp = sipIdx[[q]], lg},
    Column[Table[
      lg = linGen[sp, i];
      Row[{"   Sigma_", prS[sipNam[[q]]], " from e_", prS[sipStr[[q]][[i]]], ": ",
        Length[lg[[1]]], " nonzero states, decay = ",
        -sAbs[lg[[2]], numAll[sp]]}], {i, Length[sp]}]]],
   {q, Length[sipIdx]}]]]];

(* ---- NGM on the four siphon faces ------------------------------------ *)
(* The two saturating rates are not monomial, and the union of the siphons
   carries directions with zero spectral abscissa, so V is singular and the
   per-siphon reproduction numbers degenerate to 0; recorded as such. *)
ngm = TimeConstrained[Quiet[NGMRN[RN, rts, var]], 600, $TimedOut];
If[ListQ[ngm],
 Print[Column[{
   Row[{"NGMRN mSi = ", Map[prS[ToString[#]] &, ngm[[4]], {2}]}],
   Row[{"   par = ", ngm[[2]]}],
   Row[{"   cDFE = ", ngm[[9]]}],
   Row[{"   R0A = ", Simplify[ngm[[14]]]}],
   Row[{"   RHS agrees with gam.rts: ",
        Simplify[ngm[[1]] - RHS] === ConstantArray[0, nsp]}]}]],
 Print[Row[{"NGMRN: ", ngm}]]];


(* ===================================================================== *)
(* Inventory-scaled phase-type subgenerators and the Gumbel              *)
(* normalization.  Regression targets: Lemma "LDinvCriteria",            *)
(* Proposition "LDphaseCalculus" and Theorem "LDsiphonGumbel".           *)
(* ===================================================================== *)

(* H_Sigma = D^-1 J^T D with D = diag(w_Sigma), w the supporting inventory
   of the siphon; the killing vector is h = -H.1.  Any positive multiple of
   w gives the same H, so the extreme ray may be used unnormalized. *)
subGen[q_] := Module[{sip = sipIdx[[q]], w, dm},
  w = First[invRays[gam, sip]][[sip]];
  dm = DiagonalMatrix[w];
  {w, Inverse[dm] . Transpose[jp[[q]]] . dm}];

sgn = subGen /@ Range[Length[sipIdx]];
Print[Column[Join[
  {Row[{"inventory-scaled subgenerators H_Sigma = D^-1 J^T D"}]},
  Table[Module[{w = sgn[[q, 1]], h = sgn[[q, 2]], hv, sub},
    sub = numAll[sipIdx[[q]]]; hv = -h . ConstantArray[1, Length[w]];
    Column[{
     Row[{"--- Sigma_", prS[sipNam[[q]]], "   w = ", w}],
     Row[{"    H = ", MatrixForm[prF[h]], "    killing h = ", prF[hv]}],
     Row[{"    off-diagonals >= 0: ",
          AllTrue[Flatten[(N[h /. sub]) - DiagonalMatrix[Diagonal[N[h /. sub]]]],
           # >= -10^-12 &],
          ",  row sums <= 0: ",
          AllTrue[Total /@ N[h /. sub], # <= 10^-12 &],
          ",  h >= 0: ", AllTrue[N[hv /. sub], # >= -10^-12 &]}],
     Row[{"    eigenvalues equal those of J_perp (similarity): ",
          Chop[Sort[N[Eigenvalues[h /. sub]]] -
               Sort[N[Eigenvalues[jp[[q]] /. sub]]], 10^-10] ===
          ConstantArray[0, Length[w]]}],
     Row[{"    nonsingular (proper phase-type): ",
          Chop[Det[N[h /. sub]], 10^-12] =!= 0,
          If[Chop[Det[N[h /. sub]], 10^-12] =!= 0,
           Row[{",  mean absorption times (-H)^-1.1 = ",
            Chop[N[Inverse[-h /. sub] . ConstantArray[1, Length[w]]]]}], ""]}]}]],
   {q, Length[sipIdx]}]]]];

(* ---- Gumbel normalization from the killed lineage generator ---------- *)
(* p_A(t) = theta.Exp[tQ].1_A ~ C_A t^(q_A) e^(-rho_A t); with a simple
   dominant eigenvalue -rho the constant and the compound-Poisson mark
   coefficients are read off the Perron eigenvectors of Q:
   c_z = (theta.y) x_z with x.y = 1, and C = Sum[c_z].              *)
gumb[q_, i0_] := Module[
  {sip = sipIdx[[q]], lg, nz, qm, sub, qn, es, kk, lam, yR, esT, xL, cz},
  sip = sipIdx[[q]]; lg = linGen[sip, i0]; nz = lg[[1]];
  sub = numAll[sip]; qn = N[lg[[2]] /. sub];
  es = Eigensystem[qn]; kk = First[Ordering[Re[es[[1]]], -1]];
  lam = Re[es[[1, kk]]]; yR = Re[es[[2, kk]]];
  esT = Eigensystem[Transpose[qn]];
  xL = Re[esT[[2, First[Ordering[Re[esT[[1]]], -1]]]]];
  If[Total[yR] < 0, yR = -yR]; If[Total[xL] < 0, xL = -xL];
  xL = xL/(xL . yR);
  cz = yR[[1]] xL;                      (* theta = e_{i0} = nz[[1]] *)
  {nz, -lam, Total[cz], cz}];

(* block decay signature: rho from the blocks on paths from the start block,
   q_A + 1 = largest number of blocks attaining that abscissa on one path *)
blkSig[q_, i0_] := Module[
  {sip = sipIdx[[q]], bl = froB[[q]], abs, g, ed, src, paths, best},
  abs = Table[sAbs[jp[[q]][[b, b]], numAll[sip]], {b, bl}];
  ed = DeleteDuplicates[Flatten[Table[
     If[a =!= b && AnyTrue[Flatten[jp[[q]][[bl[[b]], bl[[a]]]]], # =!= 0 &],
      a -> b, Nothing], {a, Length[bl]}, {b, Length[bl]}], 1]];
  g = Graph[Range[Length[bl]], ed];
  src = First[Flatten[Position[bl, _?(MemberQ[#, i0] &), {1}]]];
  paths = Join[{{src}}, Flatten[Table[FindPath[g, src, tgt, Infinity, All],
     {tgt, Range[Length[bl]]}], 1]];
  paths = DeleteCases[paths, {}];
  best = Max[abs[[Flatten[paths]]]];
  {best, Max[Table[Count[abs[[pth]], best], {pth, paths}]] - 1, abs}];

Print[Column[Join[
  {Row[{"Gumbel normalization, A = the whole siphon, theta = e_i"}]},
  Table[Module[{sp = sipIdx[[q]]},
    Column[Table[Module[{gg = gumb[q, i], bs = blkSig[q, i]},
      If[gg[[2]] <= 10^-10,
       Row[{"   Sigma_", prS[sipNam[[q]]], " from e_", prS[sipStr[[q]][[i]]],
         ":  J_perp not Hurwitz, no Gumbel limit;  block abscissae ", bs[[3]]}],
       Row[{"   Sigma_", prS[sipNam[[q]]], " from e_", prS[sipStr[[q]][[i]]],
        ":  rho = ", gg[[2]], "   q = ", bs[[2]],
        "   C = ", gg[[3]], "   centering log(C/rho^q) = ",
        Log[gg[[3]]/gg[[2]]^bs[[2]]],
        "   block abscissae ", bs[[3]],
        "   product Poisson: ",
        AllTrue[Position[Total /@ gg[[1]], _?(# > 1 &)],
         Abs[gg[[4]][[First[#]]]] < 10^-10 &]}]]],
     {i, Length[sp]}]]],
   {q, Length[sipIdx]}],
  {Row[{"check p_A(t) ~ C e^(-rho t) at t = 30, ratio should be 1: ",
    Table[Module[{gg = gumb[q, 1], sp = sipIdx[[q]], lg, pA},
      lg = linGen[sp, 1];
      pA = (MatrixExp[30 N[lg[[2]] /. numAll[sp]]] .
            ConstantArray[1, Length[lg[[1]]]])[[1]];
      If[gg[[2]] > 10^-10, pA/(gg[[3]] Exp[-30 gg[[2]]]), "rho = 0"]],
     {q, Length[sipIdx]}]}]}]]];

(* ===================================================================== *)
(* Regression summary against the published values.                      *)
(* ===================================================================== *)
ordTRPF = Flatten[Position[sipNam, #] & /@ {"t", "r", "p", "f"}];
tests = {
  {"rank Gamma = 8", MatrixRank[gam] == 8},
  {"rank G = 6", MatrixRank[core] == 6},
  {"6 extreme rays of C_inv(Gamma)", Length[rayFull] == 6},
  {"4 extreme rays of C_inv(G)", Length[rayCore] == 4},
  {"conservation cone trivial", consRays === {}},
  {"4 minimal siphons", Length[mSi] == 4},
  {"dimension signature (1,1,1,1)", sigDim === {1, 1, 1, 1}},
  {"canonical partition {1..8} | {9..12}",
   R0 === Range[8] && R1 === Range[9, 12]},
  {"2 signed core conservation laws", Length[sigCons] == 2},
  {"least weights q_T, 3q_R, q_P, q_F",
   lstW[[ordTRPF]] === {{1, 1, 1, 1, 1}, {1, 3, 3, 3, 3}, {2, 2, 1}, {1, 3, 1}}},
  {"largest lineage populations (1,3,2,3)", maxLin[[ordTRPF]] === {1, 3, 2, 3}},
  {"condition 2 on all four faces", AllTrue[cond2 /@ sipIdx, TrueQ]},
  {"max count from e_i equals w*_i",
   AllTrue[Flatten[shrp, 1], #[[1]] == #[[2]] &]},
  {"Sigma_T lineage has six states", reaSt[[qT]] === {6, 6, 6, 6, 6}},
  {"Det Jhat_T = -ind(R)ind(P)ind(F)",
   Factor[Det[jh[[qT]]]] === -ind[[2]] ind[[7]] ind[[8]]},
  {"Det Jhat_F = -ind(Z1)", Factor[Det[jh[[qF]]]] === -ind[[4]]},
  {"Det Jhat_P = Det Jhat_R = 0",
   And @@ Table[Det[jh[[q]]] === 0,
     {q, Flatten[Position[sipNam, #] & /@ {"p", "r"}]}]},
  {"s(J_perp) = 0 on F_P and F_R",
   And @@ Table[sAbs[jp[[q]], numAll[sipIdx[[q]]]] == 0,
     {q, Flatten[Position[sipNam, #] & /@ {"p", "r"}]}]},
  {"s(J_perp) < 0 on F_T and F_F",
   And @@ Table[sAbs[jp[[q]], numAll[sipIdx[[q]]]] < 0,
     {q, Flatten[Position[sipNam, #] & /@ {"t", "f"}]}]},
  {"NGMRN finds the same four siphons",
   ListQ[ngm] && Sort[Sort /@ Map[ToString, ngm[[4]], {2}]] ===
     Sort[Sort /@ sipStr]},
  {"H_Sigma is a Markov subgenerator on all four faces",
   AllTrue[Range[Length[sipIdx]], Function[q, Module[{hn, sub},
     sub = numAll[sipIdx[[q]]]; hn = N[sgn[[q, 2]] /. sub];
     AllTrue[Flatten[hn - DiagonalMatrix[Diagonal[hn]]], # >= -10^-12 &] &&
     AllTrue[Total /@ hn, # <= 10^-12 &] &&
     AllTrue[-hn . ConstantArray[1, Length[hn]], # >= -10^-12 &]]]]},
  {"H_Sigma similar to J_perp^T (same spectrum)",
   AllTrue[Range[Length[sipIdx]], Function[q, Module[{sub = numAll[sipIdx[[q]]]},
     Chop[Sort[N[Eigenvalues[sgn[[q, 2]] /. sub]]] -
          Sort[N[Eigenvalues[jp[[q]] /. sub]]], 10^-10] ===
     ConstantArray[0, Length[sipIdx[[q]]]]]]]},
  {"H nonsingular exactly on F_T and F_F",
   Table[Chop[Det[N[sgn[[q, 2]] /. numAll[sipIdx[[q]]]]], 10^-12] =!= 0,
     {q, Range[Length[sipIdx]]}] ===
   Table[MemberQ[{"t", "f"}, sipNam[[q]]], {q, Range[Length[sipIdx]]}]},
  {"rho = -s(J_perp) and q = 0 on F_T and F_F",
   AllTrue[{qT, qF}, Function[q, AllTrue[Range[Length[sipIdx[[q]]]],
     Function[i, Module[{gg = gumb[q, i], bs = blkSig[q, i]},
       Abs[gg[[2]] + sAbs[jp[[q]], numAll[sipIdx[[q]]]]] < 10^-8 &&
       bs[[2]] == 0]]]]]},
  {"p_A(t) ~ C e^(-rho t) at t = 30 on F_T and F_F",
   AllTrue[{qT, qF}, Function[q, Module[{gg = gumb[q, 1], lg, pA},
     lg = linGen[sipIdx[[q]], 1];
     pA = (MatrixExp[30 N[lg[[2]] /. numAll[sipIdx[[q]]]]] .
           ConstantArray[1, Length[lg[[1]]]])[[1]];
     Abs[pA/(gg[[3]] Exp[-30 gg[[2]]]) - 1] < 10^-6]]]},
  {"product Poisson on F_T, where J_perp is irreducible",
   AllTrue[Range[Length[sipIdx[[qT]]]], Function[i, Module[{gg = gumb[qT, i]},
     AllTrue[Position[Total /@ gg[[1]], _?(# > 1 &)],
      Abs[gg[[4]][[First[#]]]] < 10^-10 &]]]]}};
Print[Column[Join[
  {Row[{"REGRESSION: ", Count[tests, {_, True}], " of ", Length[tests],
        " checks pass"}]},
  Row[{If[#[[2]] === True, "  PASS  ", "  FAIL  "], #[[1]]}] & /@ tests]]];
