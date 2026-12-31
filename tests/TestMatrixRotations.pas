// ###########################################################
// #### vmath - double-precision matrix and numerical library
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###########################################################
// MatrixRotations had NO test in the suite: a full mutation campaign scored
// 0.0% (99 of 99 mutants survived). This unit pins the four routines:
//
//   GenPlaneRotation (LAPACK dlartg) - cs, sn, r with cs*f + sn*g = r,
//     -sn*f + cs*g = 0, r = +-hypot(f,g); the r-sign rule (sign of f when
//     |f| > |g|, sign of g otherwise, no flip at |f| = |g|); the huge and
//     tiny scaling branches (including a count of 2) and their thresholds.
//   GenericApplyPlaneRotSeq LVF/LVB - row pairs rotated with (c[y], s[y]);
//     the forward and backward orders differ because the pairs overlap, so
//     each is checked against its own reference and one hand-computed case.
//     The (c = 1, s = 0) skip must not skip (c = 1, s <> 0) or (c <> 1, s = 0).
//   GenericApplyPlaneRotSeq RVF/RVB - the same for column pairs per row.
//   GenericMatrixRotate (drot) - the stride-8 fast path, the strided path
//     (including mixed strides 8/16 and sentinel padding that must survive),
//     n = 0, and the round trip (c,s) then (c,-s) = identity.
unit TestMatrixRotations;

{$MODE OBJFPC}{$H+}

interface

uses
  SysUtils, Math, fpcunit, testregistry, MatrixConst, Matrix, MatrixRotations;

type
  TMatrixRotationTests = class(TTestCase)
  private
    procedure AssertGivens(const f, g, expCs, expSn, expR, relR : double);
    procedure AssertHypot(const f, g, relTol : double; const ALabel : string);
    procedure RefRotRows(a : TDoubleMatrix; const width, height : integer;
      const c, s : array of double; const forward : boolean);
    procedure RefRotCols(a : TDoubleMatrix; const width, height : integer;
      const c, s : array of double; const forward : boolean);
    function MakeMatrix(const width, height : integer) : TDoubleMatrix;
  published
    procedure TestGivensTable;
    procedure TestGivensZeroOperands;
    procedure TestGivensSignFlipRule;
    procedure TestGivensHugeScale;
    procedure TestGivensTinyScale;
    procedure TestGivensBoundaryThresholds;
    procedure TestGivensTinyScaleExactTie;
    procedure TestGivensIdentities;
    procedure TestApplyLVFHandComputed;
    procedure TestApplyLVBHandComputed;
    procedure TestApplyLVFMatchesReference;
    procedure TestApplyLVBMatchesReference;
    procedure TestApplyLVSkipConditions;
    procedure TestApplyRVFMatchesReference;
    procedure TestApplyRVBMatchesReference;
    procedure TestApplyRVStridedBuffer;
    procedure TestMatrixRotateFastPath;
    procedure TestMatrixRotateStrided;
    procedure TestMatrixRotateRoundTrip;
  end;

implementation

{ the two thresholds in GenPlaneRotation (MatrixRotations.pas lines 45-46) }
const
  cSaveMax : double = 1.4885e+137;
  cSaveMin : double = 6.7180e-138;

procedure TMatrixRotationTests.AssertGivens(const f, g, expCs, expSn, expR, relR : double);
var
  cs, sn, r : double;
begin
  cs := -1; sn := -1; r := -2;
  GenPlaneRotation(f, g, cs, sn, r);
  AssertEquals(Format('G(%.17g,%.17g) cs', [f, g]), expCs, cs, 1e-12);
  AssertEquals(Format('G(%.17g,%.17g) sn', [f, g]), expSn, sn, 1e-12);
  if expR = 0 then
    AssertEquals(Format('G(%.17g,%.17g) r', [f, g]), 0.0, r, 0)
  else
    AssertTrue(Format('G(%.17g,%.17g) r expected %.17g got %.17g', [f, g, expR, r]),
      Abs(r - expR) <= relR * Abs(expR));
end;

procedure TMatrixRotationTests.AssertHypot(const f, g, relTol : double; const ALabel : string);
var
  cs, sn, r, h : double;
begin
  cs := -1; sn := -1; r := -2;
  GenPlaneRotation(f, g, cs, sn, r);
  h := Hypot(f, g);
  { r carries the sign of f when |f| > |g| and the sign of g otherwise, so
    it is |r| that matches hypot here (the signs are pinned by the table) }
  AssertTrue(Format('%s: |abs(r) - hypot(f,g)| rel %.3e', [ALabel, Abs(Abs(r) - h) / h]),
    Abs(Abs(r) - h) <= relTol * h);
  AssertEquals(ALabel + ': cs^2 + sn^2', 1.0, cs * cs + sn * sn, 1e-12);
  AssertTrue(Format('%s: cs*f + sn*g = %.17g vs r = %.17g', [ALabel, cs * f + sn * g, r]),
    Abs(cs * f + sn * g - r) <= relTol * h);
  AssertTrue(Format('%s: -sn*f + cs*g = %.3e', [ALabel, -sn * f + cs * g]),
    Abs(-sn * f + cs * g) <= 1e-4 * h);
end;

{ A dense matrix of consecutive values, A[row y, col x] = 10*y + x. }
function TMatrixRotationTests.MakeMatrix(const width, height : integer) : TDoubleMatrix;
var
  x, y : integer;
begin
  Result := TDoubleMatrix.Create(width, height, 0);
  for y := 0 to height - 1 do
    for x := 0 to width - 1 do
      Result.Items[x, y] := 10 * y + x;
end;

{ Reference for LVF/LVB: rotate row pairs (y, y+1) with (c[y], s[y]) in the
  forward or the backward order. Overlapping pairs make the order matter. }
procedure TMatrixRotationTests.RefRotRows(a : TDoubleMatrix; const width, height : integer;
  const c, s : array of double; const forward : boolean);
var
  x, y : integer;

  procedure Pair(const yy : integer);
  var xx : integer;
      u0, u1 : double;
  begin
    for xx := 0 to width - 1 do
    begin
      u0 := a.Items[xx, yy];
      u1 := a.Items[xx, yy + 1];
      a.Items[xx, yy + 1] := c[yy] * u1 - s[yy] * u0;
      a.Items[xx, yy] := s[yy] * u1 + c[yy] * u0;
    end;
  end;

begin
  x := 0;
  if forward then
  begin
    for y := 0 to height - 2 do
      Pair(y);
  end
  else
  begin
    for y := height - 2 downto 0 do
      Pair(y);
  end;
end;

{ Reference for RVF/RVB: rotate column pairs (x, x+1) in every row, forward or
  backward. }
procedure TMatrixRotationTests.RefRotCols(a : TDoubleMatrix; const width, height : integer;
  const c, s : array of double; const forward : boolean);
var
  x, y : integer;

  procedure Pair(const yy, xx : integer);
  var u0, u1 : double;
  begin
    u0 := a.Items[xx, yy];
    u1 := a.Items[xx + 1, yy];
    a.Items[xx + 1, yy] := c[xx] * u1 - s[xx] * u0;
    a.Items[xx, yy] := s[xx] * u1 + c[xx] * u0;
  end;

begin
  for y := 0 to height - 1 do
  begin
    if forward then
    begin
      for x := 0 to width - 2 do
        Pair(y, x);
    end
    else
    begin
      for x := width - 2 downto 0 do
        Pair(y, x);
    end;
  end;
end;

{ The (f,g) -> (cs,sn,r) table. Each row distinguishes a case of the dlartg
  contract: r carries the sign of f when |f| > |g| and the sign of g
  otherwise; the |f| = |g| rows are the boundary where no flip happens. }
procedure TMatrixRotationTests.TestGivensTable;
const
  n = 8;
  F  : array[0..7] of double = (4, -4, 4, -3, 3, -3, 3, 0.6);
  G  : array[0..7] of double = (3, 3, -3, 4, 4, 3, 3, 0.8);
  CS : array[0..7] of double = (0.8, 0.8, 0.8, -0.6, 0.6,
    -0.70710678118654746, 0.70710678118654746, 0.6);
  SN : array[0..7] of double = (0.6, -0.6, -0.6, 0.8, 0.8,
    0.70710678118654746, 0.70710678118654746, 0.8);
  R  : array[0..7] of double = (5, -5, 5, 5, 5,
    4.242640687119286, 4.242640687119286, 1);
var
  i : integer;
begin
  for i := 0 to n - 1 do
    AssertGivens(F[i], G[i], CS[i], SN[i], R[i], 1e-12);
  { (-0.6,-0.8): |f| < |g|, so r takes the sign of g and cs stays negative }
  AssertGivens(-0.6, -0.8, -0.6, -0.8, 1.0, 1e-12);
  { (3,4): cs > 0 with |f| < |g| - the mirror of the (-3,4) row }
  AssertGivens(3, 4, 0.6, 0.8, 5.0, 1e-12);
end;

procedure TMatrixRotationTests.TestGivensZeroOperands;
begin
  AssertGivens(5, 0, 1, 0, 5, 0);
  AssertGivens(-5, 0, 1, 0, -5, 0);
  AssertGivens(0, 5, 0, 1, 5, 0);
  AssertGivens(0, -5, 0, 1, -5, 0);
  AssertGivens(0, 0, 1, 0, 0, 0);
end;

{ The sign flip: it applies only when |f| > |g| AND cs < 0. `or` instead of
  `and` flips (4,3) and (-3,4) as well (r becomes -5); `>=` instead of `>`
  flips (-3,3) (r becomes -4.24). }
procedure TMatrixRotationTests.TestGivensSignFlipRule;
begin
  AssertGivens(4, 3, 0.8, 0.6, 5, 1e-12);          { |f| > |g|, cs > 0: no flip }
  AssertGivens(-3, 4, -0.6, 0.8, 5, 1e-12);        { |f| < |g|, cs < 0: no flip }
  AssertGivens(-4, 3, 0.8, -0.6, -5, 1e-12);       { |f| > |g|, cs < 0: flips }
  AssertGivens(-3, 3, -0.70710678118654746, 0.70710678118654746,
    4.242640687119286, 1e-12);                     { |f| = |g|: the boundary }
  AssertGivens(3, 3, 0.70710678118654746, 0.70710678118654746,
    4.242640687119286, 1e-12);
end;

{ The huge branch: scale >= cSaveMax. The scaled path loses ~2.6e-5 relative
  (cSaveMin * cSaveMax is 0.99997, not 1), so r is checked against hypot with
  that tolerance while cs/sn are exact to 1e-12. (1e290,3e290) takes TWO
  scaling steps, which pins the repeat loop and the count loop. }
procedure TMatrixRotationTests.TestGivensHugeScale;
var
  cs, sn, r : double;
begin
  AssertHypot(1e200, 3e200, 1e-4, 'huge 1e200/3e200');
  cs := -1; sn := -1; r := -2;
  GenPlaneRotation(1e200, 3e200, cs, sn, r);
  AssertEquals('huge cs', 0.31622776601683794, cs, 1e-12);
  AssertEquals('huge sn', 0.94868329805051377, sn, 1e-12);

  AssertHypot(1e290, 3e290, 2e-4, 'huge count=2');
  cs := -1; sn := -1; r := -2;
  GenPlaneRotation(1e290, 3e290, cs, sn, r);
  AssertEquals('huge count=2 cs', 0.31622776601683794, cs, 1e-12);
  AssertEquals('huge count=2 sn', 0.94868329805051377, sn, 1e-12);

  { one operand tiny: the max in scale decides the branch; taking the min
    instead would square 1e200 and overflow to inf }
  AssertHypot(1e200, 1.0, 1e-4, 'huge mixed 1e200/1');
  AssertHypot(1.0, 1e200, 1e-4, 'huge mixed 1/1e200');
  AssertHypot(1e160, 1e-160, 1e-4, 'huge mixed 1e160/1e-160');
end;

{ The tiny branch: scale <= cSaveMin. }
procedure TMatrixRotationTests.TestGivensTinyScale;
var
  cs, sn, r : double;
begin
  AssertHypot(1e-200, 3e-200, 1e-4, 'tiny 1e-200/3e-200');
  cs := -1; sn := -1; r := -2;
  GenPlaneRotation(1e-200, 3e-200, cs, sn, r);
  AssertEquals('tiny cs', 0.31622776601683794, cs, 1e-12);
  AssertEquals('tiny sn', 0.94868329805051377, sn, 1e-12);

  AssertHypot(1e-290, 3e-290, 2e-4, 'tiny count=2');
  cs := -1; sn := -1; r := -2;
  GenPlaneRotation(1e-290, 3e-290, cs, sn, r);
  AssertEquals('tiny count=2 cs', 0.31622776601683794, cs, 1e-12);
  AssertEquals('tiny count=2 sn', 0.94868329805051377, sn, 1e-12);

  { one operand of order 1: the branch is the normal one, so r is exact
    (a min instead of max would take the tiny path and return 0.99997) }
  AssertGivens(1e-200, 1.0, 1e-200, 1.0, 1.0, 1e-12);
  AssertGivens(1.0, 1e-200, 1.0, 1e-200, 1.0, 1e-12);
end;

{ The two thresholds are inclusive: at scale = cSaveMax the scaled path runs
  (r = 1.48846174555e137, not the normal path's 1.4885e137), and at
  scale = cSaveMin the tiny path runs (r = 7.5107593049467477e-138, not
  cSaveMin*sqrt(1.25) = 7.5109...e-138). }
procedure TMatrixRotationTests.TestGivensBoundaryThresholds;
begin
  AssertGivens(cSaveMax, 1.0, 1.0, 6.7181726570372858e-138,
    1.4884617455500001e137, 1e-12);
  AssertGivens(1.0, cSaveMax, 6.7181726570372858e-138, 1.0,
    1.4884617455500001e137, 1e-12);
  AssertGivens(cSaveMin, 0.5 * cSaveMin, 0.89442719099991586,
    0.44721359549995793, 7.5107593049467477e-138, 1e-12);
  AssertGivens(0.5 * cSaveMin, cSaveMin, 0.44721359549995793,
    0.89442719099991586, 7.5107593049467477e-138, 1e-12);
  { below both thresholds: the normal path is exact }
  AssertGivens(0.5, 0.5 * cSaveMin, 1.0, 6.7180000000000001e-138, 0.5, 1e-12);
end;

{ cs^2 + sn^2 = 1, cs*f + sn*g = r and -sn*f + cs*g = 0 over a spread of
  magnitudes, including the scaled paths. }
procedure TMatrixRotationTests.TestGivensIdentities;
const
  n = 10;
  F : array[0..9] of double = (1, 3, -7, 0.001, -2.5, 1e150, 1e-150, 12345,
    -0.25, 4.5);
  G : array[0..9] of double = (2, -5, 2, 0.003, 3.5, 3e150, 7e-150, -54321,
    0.75, -1.5);
var
  i : integer;
begin
  for i := 0 to n - 1 do
    AssertHypot(F[i], G[i], 1e-4, Format('identity %d', [i]));
end;

{ The tiny scaling loop's exit test is strict (`until scale > cSaveMin`).
  f = cSaveMin / cSaveMax gives f * cSaveMax = cSaveMin EXACTLY (measured),
  so the loop must take a second step: r comes back through two
  (x cSaveMin) corrections, 5.0457281010632249e-275, not the one-step value
  5.04588...e-275 that `>=` would return. }
procedure TMatrixRotationTests.TestGivensTinyScaleExactTie;
const
  f : double = 4.5132683909976484e-275;   { cSaveMin / cSaveMax }
begin
  AssertTrue('tie: f*cSaveMax = cSaveMin', (f * cSaveMax) = cSaveMin);
  AssertGivens(f, 0.5 * f, 0.89442719099991586, 0.44721359549995793,
    5.0457281010632249e-275, 1e-12);
  AssertGivens(f, f, 0.70710678118654746, 0.70710678118654746,
    6.3823973013104223e-275, 1e-12);
end;

{ Hand-computed: A = [[0,1],[10,11],[20,21]] with c = [0.6, 0.8],
  s = [0.8, -0.6]. LVF rotates pair (0,1) first, then (1,2) on the already
  updated row 1, so the answer differs from LVB (whose probe values are below
  in TestApplyLVBHandComputed). }
procedure TMatrixRotationTests.TestApplyLVFHandComputed;
var
  a : TDoubleMatrix;
  c, s : array[0..1] of double;
begin
  a := MakeMatrix(2, 3);
  c[0] := 0.6; s[0] := 0.8; c[1] := 0.8; s[1] := -0.6;
  try
    GenericApplyPlaneRotSeqLVF(2, 3, a.StartElement, a.LineWidth, @c[0], @s[0]);
    AssertEquals('LVF row0 col0', 8.0, a.Items[0, 0], 1e-12);
    AssertEquals('LVF row0 col1', 9.4, a.Items[1, 0], 1e-12);
    AssertEquals('LVF row1 col0', -7.2, a.Items[0, 1], 1e-12);
    AssertEquals('LVF row1 col1', -7.96, a.Items[1, 1], 1e-12);
    AssertEquals('LVF row2 col0', 19.6, a.Items[0, 2], 1e-12);
    AssertEquals('LVF row2 col1', 20.28, a.Items[1, 2], 1e-12);
  finally
    a.Free;
  end;
end;

procedure TMatrixRotationTests.TestApplyLVBHandComputed;
var
  a : TDoubleMatrix;
  c, s : array[0..1] of double;
begin
  a := MakeMatrix(2, 3);
  c[0] := 0.6; s[0] := 0.8; c[1] := 0.8; s[1] := -0.6;
  try
    GenericApplyPlaneRotSeqLVB(2, 3, a.StartElement, a.LineWidth, @c[0], @s[0]);
    AssertEquals('LVB row0 col0', -3.2, a.Items[0, 0], 1e-12);
    AssertEquals('LVB row0 col1', -2.44, a.Items[1, 0], 1e-12);
    AssertEquals('LVB row1 col0', -2.4, a.Items[0, 1], 1e-12);
    AssertEquals('LVB row1 col1', -3.08, a.Items[1, 1], 1e-12);
    AssertEquals('LVB row2 col0', 22.0, a.Items[0, 2], 1e-12);
    AssertEquals('LVB row2 col1', 23.4, a.Items[1, 2], 1e-12);
  finally
    a.Free;
  end;
end;

procedure TMatrixRotationTests.TestApplyLVFMatchesReference;
const
  cW = 4;
  cH = 5;
var
  a, ref_ : TDoubleMatrix;
  c, s : array[0..3] of double;
  x, y : integer;
begin
  a := MakeMatrix(cW, cH);
  ref_ := MakeMatrix(cW, cH);
  try
    for y := 0 to cH - 2 do
    begin
      c[y] := Cos(0.3 * (y + 1));
      s[y] := Sin(0.35 * (y + 2));
    end;
    { one identity pair inside the sequence: the skip must leave its rows }
    c[2] := 1.0; s[2] := 0.0;

    GenericApplyPlaneRotSeqLVF(cW, cH, a.StartElement, a.LineWidth, @c[0], @s[0]);
    RefRotRows(ref_, cW, cH, c, s, True);
    for y := 0 to cH - 1 do
      for x := 0 to cW - 1 do
        AssertEquals(Format('LVF [%d,%d]', [x, y]), ref_.Items[x, y], a.Items[x, y], 1e-12);
  finally
    ref_.Free; a.Free;
  end;
end;

procedure TMatrixRotationTests.TestApplyLVBMatchesReference;
const
  cW = 4;
  cH = 5;
var
  a, ref_ : TDoubleMatrix;
  c, s : array[0..3] of double;
  x, y : integer;
begin
  a := MakeMatrix(cW, cH);
  ref_ := MakeMatrix(cW, cH);
  try
    for y := 0 to cH - 2 do
    begin
      c[y] := Cos(0.3 * (y + 1));
      s[y] := Sin(0.35 * (y + 2));
    end;
    c[1] := 1.0; s[1] := 0.0;

    GenericApplyPlaneRotSeqLVB(cW, cH, a.StartElement, a.LineWidth, @c[0], @s[0]);
    RefRotRows(ref_, cW, cH, c, s, False);
    for y := 0 to cH - 1 do
      for x := 0 to cW - 1 do
        AssertEquals(Format('LVB [%d,%d]', [x, y]), ref_.Items[x, y], a.Items[x, y], 1e-12);
  finally
    ref_.Free; a.Free;
  end;
end;

{ The skip condition is `(c <> 1) or (s <> 0)`: a (c = 1, s <> 0) pair must
  still rotate (it swaps mass between rows) and so must a (c <> 1, s = 0) pair
  (it scales a row). `and` instead of `or` skips both; `<>` -> `=` skips one
  each way. }
procedure TMatrixRotationTests.TestApplyLVSkipConditions;
var
  a, ref_ : TDoubleMatrix;
  c, s : array[0..1] of double;
  x, y : integer;
begin
  c[0] := 1.0; s[0] := 0.5;      { c = 1, s <> 0 }
  c[1] := 0.6; s[1] := 0.0;      { c <> 1, s = 0 }
  a := MakeMatrix(3, 3);
  ref_ := MakeMatrix(3, 3);
  try
    GenericApplyPlaneRotSeqLVF(3, 3, a.StartElement, a.LineWidth, @c[0], @s[0]);
    RefRotRows(ref_, 3, 3, c, s, True);
    { the reference really differs from the input, so a skipped pair fails }
    AssertTrue('reference moves the data', Abs(ref_.Items[0, 0]) > 1e-3);
    for y := 0 to 2 do
      for x := 0 to 2 do
        AssertEquals(Format('LVF skip [%d,%d]', [x, y]), ref_.Items[x, y], a.Items[x, y], 1e-12);
    AssertTrue('row 0 changed', Abs(a.Items[0, 0] - 0.0) > 1e-3);
    AssertTrue('row 1 changed (scaled)', Abs(a.Items[0, 2] - 20.0) > 1e-3);
  finally
    ref_.Free; a.Free;
  end;

  c[0] := 1.0; s[0] := 0.0;
  c[1] := 1.0; s[1] := 0.0;
  a := MakeMatrix(3, 3);
  ref_ := MakeMatrix(3, 3);
  try
    GenericApplyPlaneRotSeqLVB(3, 3, a.StartElement, a.LineWidth, @c[0], @s[0]);
    for y := 0 to 2 do
      for x := 0 to 2 do
        AssertEquals(Format('identity pair [%d,%d]', [x, y]), ref_.Items[x, y], a.Items[x, y], 0);
  finally
    ref_.Free; a.Free;
  end;

  { the same two conditions through LVB (its own skip line), and the two
    constants themselves: (c = 2, s = 0) scales a pair and (c = 1, s = 1)
    swaps it - each must run }
  c[0] := 1.0; s[0] := 0.5;
  c[1] := 0.6; s[1] := 0.0;
  a := MakeMatrix(3, 3);
  ref_ := MakeMatrix(3, 3);
  try
    GenericApplyPlaneRotSeqLVB(3, 3, a.StartElement, a.LineWidth, @c[0], @s[0]);
    RefRotRows(ref_, 3, 3, c, s, False);
    for y := 0 to 2 do
      for x := 0 to 2 do
        AssertEquals(Format('LVB skip [%d,%d]', [x, y]), ref_.Items[x, y], a.Items[x, y], 1e-12);
  finally
    ref_.Free; a.Free;
  end;

  c[0] := 2.0; s[0] := 0.0;      { c = 2, s = 0: scales }
  c[1] := 1.0; s[1] := 1.0;      { c = 1, s = 1: swaps }
  a := MakeMatrix(3, 3);
  ref_ := MakeMatrix(3, 3);
  try
    GenericApplyPlaneRotSeqLVF(3, 3, a.StartElement, a.LineWidth, @c[0], @s[0]);
    RefRotRows(ref_, 3, 3, c, s, True);
    for y := 0 to 2 do
      for x := 0 to 2 do
        AssertEquals(Format('LVF c2/s1 [%d,%d]', [x, y]), ref_.Items[x, y], a.Items[x, y], 1e-12);
  finally
    ref_.Free; a.Free;
  end;

  { the same pair values through the backward routine (its own skip line) }
  a := MakeMatrix(3, 3);
  ref_ := MakeMatrix(3, 3);
  try
    GenericApplyPlaneRotSeqLVB(3, 3, a.StartElement, a.LineWidth, @c[0], @s[0]);
    RefRotRows(ref_, 3, 3, c, s, False);
    for y := 0 to 2 do
      for x := 0 to 2 do
        AssertEquals(Format('LVB c2/s1 [%d,%d]', [x, y]), ref_.Items[x, y], a.Items[x, y], 1e-12);
  finally
    ref_.Free; a.Free;
  end;
end;

procedure TMatrixRotationTests.TestApplyRVFMatchesReference;
const
  cW = 4;
  cH = 3;
var
  a, refF, refB : TDoubleMatrix;
  c, s : array[0..2] of double;
  x, y : integer;
begin
  a := MakeMatrix(cW, cH);
  refF := MakeMatrix(cW, cH);
  refB := MakeMatrix(cW, cH);
  try
    for x := 0 to cW - 2 do
    begin
      c[x] := Cos(0.4 * (x + 1));
      s[x] := Sin(0.45 * (x + 2));
    end;
    GenericApplyPlaneRotSeqRVF(cW, cH, a.StartElement, a.LineWidth, @c[0], @s[0]);
    RefRotCols(refF, cW, cH, c, s, True);
    RefRotCols(refB, cW, cH, c, s, False);
    { width 4 has overlapping column pairs, so the two orders differ }
    AssertTrue('RVF order matters here', Abs(refF.Items[0, 0] - refB.Items[0, 0]) > 1e-6);
    for y := 0 to cH - 1 do
      for x := 0 to cW - 1 do
        AssertEquals(Format('RVF [%d,%d]', [x, y]), refF.Items[x, y], a.Items[x, y], 1e-12);
  finally
    refB.Free; refF.Free; a.Free;
  end;
end;

procedure TMatrixRotationTests.TestApplyRVBMatchesReference;
const
  cW = 4;
  cH = 3;
var
  a, refB : TDoubleMatrix;
  c, s : array[0..2] of double;
  x, y : integer;
begin
  a := MakeMatrix(cW, cH);
  refB := MakeMatrix(cW, cH);
  try
    for x := 0 to cW - 2 do
    begin
      c[x] := Cos(0.4 * (x + 1));
      s[x] := Sin(0.45 * (x + 2));
    end;
    GenericApplyPlaneRotSeqRVB(cW, cH, a.StartElement, a.LineWidth, @c[0], @s[0]);
    RefRotCols(refB, cW, cH, c, s, False);
    for y := 0 to cH - 1 do
      for x := 0 to cW - 1 do
        AssertEquals(Format('RVB [%d,%d]', [x, y]), refB.Items[x, y], a.Items[x, y], 1e-12);
  finally
    refB.Free; a.Free;
  end;
end;

{ A caller-stride buffer: the row rotation must step by LineWidthA and must
  not touch the padding, so the padding holds a sentinel (1e3). }
procedure TMatrixRotationTests.TestApplyRVStridedBuffer;
const
  cW = 3;
  cH = 4;
  cPad = 2;
  cSent = 1e3;
var
  buf : PDouble;
  stride : NativeInt;
  c, s : array[0..2] of double;
  x, y : integer;
  v : double;

  function At(const yy, xx : integer) : PDouble;
  begin
    Result := PDouble(PByte(buf) + NativeInt(yy) * stride + NativeInt(xx) * SizeOf(double));
  end;

begin
  stride := (cW + cPad) * SizeOf(double);
  buf := GetMem(cH * stride);
  try
    for y := 0 to cH - 1 do
    begin
      for x := 0 to cW - 1 do
        At(y, x)^ := 10 * y + x;
      for x := cW to cW + cPad - 1 do
        At(y, x)^ := cSent;
    end;
    for x := 0 to cW - 2 do
    begin
      c[x] := Cos(0.5 * (x + 1));
      s[x] := Sin(0.55 * (x + 2));
    end;
    GenericApplyPlaneRotSeqRVF(cW, cH, buf, stride, @c[0], @s[0]);

    { row 0 = [0, 1, 2]: pair (0,1) first, then pair (1,2) on the updated [1] }
    AssertEquals('strided RVF [0,0]', s[0] * 1 + c[0] * 0, At(0, 0)^, 1e-12);
    AssertEquals('strided RVF [1,0]', s[1] * 2 + c[1] * (c[0] * 1 - s[0] * 0),
      At(0, 1)^, 1e-12);
    AssertEquals('strided RVF [2,0]', c[1] * 2 - s[1] * (c[0] * 1 - s[0] * 0),
      At(0, 2)^, 1e-12);
    for y := 0 to cH - 1 do
      for x := cW to cW + cPad - 1 do
        AssertEquals(Format('padding [%d,%d]', [x, y]), cSent, At(y, x)^, 0);
    for y := 1 to cH - 1 do
    begin
      v := At(y, 0)^;
      AssertTrue(Format('row %d rotated (%.6g)', [y, v]), Abs(v - (10 * y)) > 1e-6);
    end;
  finally
    FreeMem(buf);
  end;
end;

{ The stride-8 fast path of drot: x' = c*x + s*y, y' = c*y - s*x. }
procedure TMatrixRotationTests.TestMatrixRotateFastPath;
const
  n = 4;
var
  x, y : array[0..3] of double;
  i : integer;
begin
  for i := 0 to n - 1 do
  begin
    x[i] := i + 1;          { 1, 2, 3, 4 }
    y[i] := i + 5;          { 5, 6, 7, 8 }
  end;
  GenericMatrixRotate(n, @x[0], SizeOf(double), @y[0], SizeOf(double), 0.6, 0.8);
  for i := 0 to n - 1 do
  begin
    AssertEquals(Format('x[%d]', [i]), 0.6 * (i + 1) + 0.8 * (i + 5), x[i], 1e-12);
    AssertEquals(Format('y[%d]', [i]), 0.6 * (i + 5) - 0.8 * (i + 1), y[i], 1e-12);
  end;
  { n = 0 leaves both vectors alone }
  x[0] := 7; y[0] := 9;
  GenericMatrixRotate(0, @x[0], SizeOf(double), @y[0], SizeOf(double), 0.6, 0.8);
  AssertEquals('n=0 x', 7.0, x[0], 0);
  AssertEquals('n=0 y', 9.0, y[0], 0);
  { n = 1 rotates the single pair }
  x[0] := 2; y[0] := 3;
  GenericMatrixRotate(1, @x[0], SizeOf(double), @y[0], SizeOf(double), 0.6, 0.8);
  AssertEquals('n=1 x', 0.6 * 2 + 0.8 * 3, x[0], 1e-12);
  AssertEquals('n=1 y', 0.6 * 3 - 0.8 * 2, y[0], 1e-12);
end;

{ The strided path: stride 16 (every other double) with sentinels between,
  and a MIXED case (dx stride 8, dy stride 16) that a `LineWidthDX = 8 or
  LineWidthDY = 8` fast-path test would get wrong. }
procedure TMatrixRotationTests.TestMatrixRotateStrided;
const
  n = 3;
  cSent = 99.0;
var
  bx, by : array[0..7] of double;
  i : integer;
begin
  for i := 0 to 7 do
  begin
    bx[i] := cSent;
    by[i] := cSent;
  end;
  bx[0] := 1; bx[2] := 2; bx[4] := 3;
  by[0] := 5; by[2] := 6; by[4] := 7;
  GenericMatrixRotate(n, @bx[0], 2 * SizeOf(double), @by[0], 2 * SizeOf(double), 0.6, 0.8);
  for i := 0 to n - 1 do
  begin
    AssertEquals(Format('stride x[%d]', [i]), 0.6 * (i + 1) + 0.8 * (i + 5), bx[2 * i], 1e-12);
    AssertEquals(Format('stride y[%d]', [i]), 0.6 * (i + 5) - 0.8 * (i + 1), by[2 * i], 1e-12);
    AssertEquals(Format('stride sx[%d]', [i]), cSent, bx[2 * i + 1], 0);
    AssertEquals(Format('stride sy[%d]', [i]), cSent, by[2 * i + 1], 0);
  end;

  { mixed: x contiguous (stride 8), y strided (stride 16) }
  for i := 0 to 7 do
  begin
    bx[i] := cSent;
    by[i] := cSent;
  end;
  bx[0] := 1; bx[1] := 2; bx[2] := 3;
  by[0] := 5; by[2] := 6; by[4] := 7;
  GenericMatrixRotate(n, @bx[0], SizeOf(double), @by[0], 2 * SizeOf(double), 0.6, 0.8);
  for i := 0 to n - 1 do
  begin
    AssertEquals(Format('mixed x[%d]', [i]), 0.6 * (i + 1) + 0.8 * (i + 5), bx[i], 1e-12);
    AssertEquals(Format('mixed y[%d]', [i]), 0.6 * (i + 5) - 0.8 * (i + 1), by[2 * i], 1e-12);
    AssertEquals(Format('mixed sy[%d]', [i]), cSent, by[2 * i + 1], 0);
  end;
end;

{ Applying (c,s) and then (c,-s) is the identity (fast path). }
procedure TMatrixRotationTests.TestMatrixRotateRoundTrip;
const
  n = 5;
var
  x, y : array[0..4] of double;
  i : integer;
begin
  for i := 0 to n - 1 do
  begin
    x[i] := 0.3 * i - 0.7;
    y[i] := 1.1 - 0.2 * i;
  end;
  GenericMatrixRotate(n, @x[0], SizeOf(double), @y[0], SizeOf(double), 0.6, 0.8);
  GenericMatrixRotate(n, @x[0], SizeOf(double), @y[0], SizeOf(double), 0.6, -0.8);
  for i := 0 to n - 1 do
  begin
    AssertEquals(Format('round trip x[%d]', [i]), 0.3 * i - 0.7, x[i], 1e-12);
    AssertEquals(Format('round trip y[%d]', [i]), 1.1 - 0.2 * i, y[i], 1e-12);
  end;
end;

initialization
  RegisterTest(TMatrixRotationTests);
end.
