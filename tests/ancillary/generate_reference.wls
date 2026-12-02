(* 30-digit reference values of the arXiv:2606.21702 ancillary coefficient functions, straight from the files.
   usage: wolframscript -file generate_reference.wls ANC_DIR points.txt reference.txt [labels...]
   ANC_DIR: the ancillary files of arXiv:2606.21702 (roots.m, sqrtmast.m, cis_*.m). Needs GiNaC's ginsh.
   points.txt: xr z per line (doubles; used exactly); xr is the rescaled variable of the process.
   Output per line: label xr z, then for c2, cL, c3 and each of delta, plus, regular the coefficients of LL^0, LL^1, LL^2
   (27 numbers). plus = sum_k a_k log(1-xr)^k/(1-xr) at xr, from DD[k, 1-xr] = [log^k(1-xr)/(1-xr)]_+.
   QCD colour factors, Nf = 3, Nh = 1, tr = 1/2. GPLs G(a1..an; y) are evaluated by GiNaC (ginsh, 50 digits) with
   the arguments computed at 60 digits; everything else by Mathematica at 60 digits. *)
ginsh = If[Environment["GINSH"] =!= $Failed, Environment["GINSH"], "ginsh"];
wp = 60;
gnr[a_] := ToString[NumberForm[N[a, wp], wp, ExponentFunction -> (Null &), NumberPadding -> {"", ""}]];
gnum[a_] := Which[IntegerQ[a], ToString[a], Head[a] === Rational, ToString[Numerator[a]] <> "/" <> ToString[Denominator[a]],
   Im[N[a, wp]] == 0, gnr[Re[a]], True, "(" <> gnr[Re[a]] <> "+(" <> gnr[Im[a]] <> ")*I)"];
gstr[g0[as__, y_]] := "evalf(G({" <> StringRiffle[gnum /@ {as}, ","] <> "}," <> gnum[y] <> "));";
gpar[l_] := ToExpression[StringReplace[l, {"E" -> "*^", " " -> "", "I" -> "I"}], InputForm];
(* GPLs with complex argument (GiNaC leaves them unevaluated): nested integrals along the straight path from 0 to y,
   G(a, w; y) = int_0^1 dt y/(t y - a) G(w; t y); only needed for letters away from the path (checked) *)
gc[{a_}, y_?NumericQ] := If[a == 0, Log[y], Log[1 - y/a]];
gc[{a_, w__}, y_?NumericQ] := If[a == 0 && Union[{w}] === {0}, Log[y]^(Length[{w}] + 1)/(Length[{w}] + 1)!,
   Module[{t}, NIntegrate[y/(t y - a) gc[{w}, t y], {t, 0, 1}, WorkingPrecision -> 45, PrecisionGoal -> 30, MaxRecursion -> 30]]];
gcm[w_, y_] := gcm[w, y] = gc[w, y];   (* the complex-argument GPLs depend on z only: computed once per z *)
gpls[gs_] := Module[{cx = Select[gs, Im[Last[#]] != 0 &], re, vr, vc},
   re = Complement[gs, cx];
   vr = If[re === {}, {}, gplsGinsh[re]];
   vc = Table[gcm[List @@ Most[g], Last[g]], {g, cx}];
   (List @@ gs) /. Join[Thread[re -> vr], Thread[cx -> vc]]];
gplsGinsh[gs_] := Module[{out, ls},
   out = RunProcess[{ginsh}, "StandardOutput", StringJoin["Digits=50;\n", StringRiffle[gstr /@ gs, "\n"], "\nquit;\n"]];
   ls = Select[StringSplit[out, "\n"], StringLength[StringTrim[#]] > 0 &];
   If[Length[ls] =!= Length[gs] + 1, Print["ginsh output mismatch: ", Length[ls], " lines for ", Length[gs], " GPLs"]; Print[out]; Exit[1]];
   gpar /@ Rest[ls]];
{anc, ptsFile, outFile} = $ScriptCommandLine[[2 ;; 4]];
want = $ScriptCommandLine[[5 ;;]];
pts = SetPrecision[Import[ptsFile, "Table"], Infinity];
ld[f_] := Get[FileNameJoin[{anc, f}]];
rts = ld["roots.m"]; sqm = ld["sqrtmast.m"];
col = {Cf -> 4/3, Ca -> 3, tr -> 1/2, Nf -> 3, Nh -> 1};
(* label -> {file, {c2, cL, c3 labels (None = 0)}, n masses (rescaling of x in the roots), variable} *)
spec = {
  "LO_q1" -> {"cis_LO_q1.m", {"c_{2;q}^{(0),[1]}", "c_{L;q}^{(0),[1]}", "c_{3;q}^{(0),[1]}"}, 1, xr},
  "NLO_q1" -> {"cis_NLO_q1.m", {"c_{2;q}^{(1),[1]}", "c_{L;q}^{(1),[1]}", "c_{3;q}^{(1),[1]}"}, 1, xr},
  "NLO_g1" -> {"cis_NLO_g1.m", {"c_{2;g}^{(1),[1]}", "c_{L;g}^{(1),[1]}", "c_{3;g}^{(1),[1]}"}, 1, xr},
  "NNLO_q0" -> {"cis_NNLO_q0.m", {"c_{2;q_{NS};n_h}^{(2),[0]}", "c_{L;q_{NS};n_h}^{(2),[0]}", "c_{3;q_{NS};n_h}^{(2),[0]}"}, 0, x},
  "NNLO_g0" -> {"cis_NNLO_g0.m", {"c_{2;g;n_h}^{(2),[0]}", "c_{L;g;n_h}^{(2),[0]}", None}, 0, x},
  "NNLO_q1_ns" -> {"cis_NNLO_q1.m", {"c_{2;q_{NS}}^{(2),[1]}", "c_{L;q_{NS}}^{(2),[1]}", "c_{3;q_{NS}}^{(2),[1]}"}, 1, xr},
  "NNLO_q1_nsb" -> {"cis_NNLO_q1.m", {"c_{2;\bar{q}_{{NS}_{\bar{q}q}}}^{(2),[1]}", "c_{L;\bar{q}_{{NS}_{\bar{q}q}}}^{(2),[1]}", "c_{3;\bar{q}_{{NS}_{\bar{q}q}}}^{(2),[1]}"}, 1, xr},
  "NNLO_q1_ps" -> {"cis_NNLO_q1.m", {"c_{2;q_{PS}}^{(2),[1]}", "c_{L;q_{PS}}^{(2),[1]}", "c_{3;q_{PS}}^{(2),[1]}"}, 1, xr},
  "NNLO_g1" -> {"cis_NNLO_g1.m", {"c_{2;g}^{(2),[1]}", "c_{L;g}^{(2),[1]}", "c_{3;g}^{(2),[1]}"}, 1, xr},
  "NNLO_q2" -> {"cis_NNLO_q2.m", {"c_{2;q}^{(2),[2]}", "c_{L;q}^{(2),[2]}", "c_{3;q}^{(2),[2]}"}, 2, xr2},
  "NNLO_q3sm" -> {"cis_NNLO_q3sm.m", {"c_{2;q}^{(2),[3]}", "c_{L;q}^{(2),[3]}", "c_{3;q}^{(2),[3]}"}, 3, xr3},
  "NNLO_q3thsm" -> {"cis_NNLO_q3thsm.m", {"c_{2;q}^{(2),[3]}", "c_{L;q}^{(2),[3]}", "c_{3;q}^{(2),[3]}"}, 3, xr3}};
If[want =!= {}, spec = Select[spec, MemberQ[want, #[[1]]] &]];
(* e is linear in delta[1 - v] and DD[k, 1 - v]: {delta, plus (sum_k a_k log(1-v)^k/(1-v)), regular} by substitution *)
split[e_, v_] := Module[{r = e /. {delta[_] -> 0, DD[__] -> 0}, kmax = Max[Append[Cases[e, DD[k_, _] :> k, Infinity], -1]]},
   {(e /. {delta[_] -> 1, DD[__] -> 0}) - r,
    Sum[((e /. {delta[_] -> 0, DD[k, _] -> 1, DD[__] -> 0}) - r) Log[1 - v]^k/(1 - v), {k, 0, kmax}], r}];
str = OpenWrite[outFile];
fmt[v_] := ToString[CForm[N[Re[v], 25]]];
Do[
  {lab, {file, labs, n, v}} = List @@ s;
  rules = ld[file];
  parts = Table[If[l === None, {0, 0, 0}, split[(l /. rules) /. col /. rts /. x -> v/(1 + n^2 z) /. G0 -> g0, v]], {l, labs}];
  If[n == 0, parts = parts /. v -> x];
  (* square-root masters: evaluated once per point from their GPL form in sqrtmast.m *)
  sqs = Union[Cases[parts, _sqrm, Infinity]];
  sqdefs = Table[(q /. sqm) /. rts /. x -> v/(1 + n^2 z) /. G0 -> g0, {q, sqs}];
  If[!FreeQ[sqdefs, sqrm], Print["unresolved square-root master in ", lab]; Exit[1]];
  gsym = Union[Cases[{parts, sqdefs}, _g0, Infinity]];
  Print[lab, ": ", Length[gsym], " distinct GPLs, ", Length[sqs], " square-root masters; ", ByteCount[parts], " bytes"];
  Do[
    {xv, zv} = p;
    rep = {v -> N[xv, wp], z -> N[zv, wp]};
    gv = If[gsym === {}, {}, gpls[gsym /. rep]];
    imax = Max[Append[Abs[Im[gv]], 0]];
    (* GPLs of an imaginary argument occur for 0m at z > 1/4; the result must stay real (checked below) *)
    gr = Thread[gsym -> gv];
    sqv = N[sqdefs /. gr /. rep, wp];
    num = parts /. Thread[sqs -> sqv] /. gr /. rep;
    (* coefficients of LL^0, LL^1, LL^2 from LL = 0, 1, -1 (the coefficients are at most quadratic in LL) *)
    If[Max[Abs[Im[N[num /. LL -> 1, 30]]]] > 10^-20, Print[lab, " complex result at ", N[p, 6], ": max |Im| = ", N[Max[Abs[Im[N[num /. LL -> 1, 30]]]], 3]]];
    vals = Map[With[{f0 = N[# /. LL -> 0, wp], fp = N[# /. LL -> 1, wp], fm = N[# /. LL -> -1, wp]}, {f0, (fp - fm)/2, (fp + fm)/2 - f0}] &, num, {2}];
    WriteString[str, StringRiffle[Join[{lab, fmt[xv], fmt[zv]}, fmt /@ Flatten[vals]], " "] <> "\n"],
    {p, pts}],
  {s, spec}];
Close[str];
