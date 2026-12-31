// ###########################################################
// #### vmath - double-precision matrix and numerical library
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###########################################################
// expm (MtxUtilFunc): the matrix exponential, checked against CLOSED FORMS and
// against the defining identity rather than against a stored copy of its own
// output.
//
// Why these cases: a first mutation campaign over MtxUtilFunc scored 0% - expm
// is reached only by Node2Vec and no test called it, so every mutant survived
// (trace-shift sign, the 2^-s scaling, the squaring loop, all eight Pade
// coefficients, both balancing hooks). These tests are chosen so each of those
// steps has a value it alone determines:
//
//   expm(diagonal)    = diagonal of exp()           (the whole Pade + scaling path)
//   trace in (0, 1)   kills `tr > 1` on BOTH guards  (shift skipped, or undo skipped)
//   rotation generator = closed form cos/sin        (norm > 1, so s >= 2 squarings)
//   nilpotent upper triangular = I + A + A^2/2      (exact, no exp() at all)
//   symmetric 2x2     = 0.5*(e^(a+b) +- e^(a-b))    (non-diagonal, a2 != 0)
//   expm(A)*expm(-A)  = I                           (general non-symmetric A)
//   small A           = I + A + O(|A|^2)
//   [[0,1e12],[1e-12,0]] = cosh/sinh(1)             (balancing: without it the
//                                                    2^-40 scaling + 40 squarings
//                                                    lose the answer)
//
// The tolerance is relative to max(1, |expected|) per element: the balanced case
// has entries at 1e12 and 1e-12 in one matrix.
unit TestExpm;

{$MODE OBJFPC}{$H+}

interface

uses
  SysUtils, Math, fpcunit, testregistry, Matrix, MtxUtilFunc;

type
  TExpmTests = class(TTestCase)
  private
    function Diag(const AValues : array of double) : TDoubleMatrix;
    procedure AssertNear(const ALabel : string; const AExpected, AActual : TDoubleMatrix;
      const ARelTolerance : double);
  published
    procedure TestZeroMatrixGivesIdentity;
    procedure TestDiagonalGivesExponentials;
    procedure TestSmallPositiveTraceIsShiftedAndRestored;
    procedure TestNilpotentTriangularIsExact;
    procedure TestRotationGeneratorIsExact;
    procedure TestSymmetricTwoByTwoClosedForm;
    procedure TestInversePairMultipliesToIdentity;
    procedure TestSmallMatrixIsFirstOrder;
    procedure TestBalancedLargeDynamicRange;
    procedure TestIMatrixOverloadMatches;
  end;

implementation

function TExpmTests.Diag(const AValues : array of double) : TDoubleMatrix;
var
  i, n : integer;
begin
  n := Length(AValues);
  Result := TDoubleMatrix.Create(n, n, 0);
  for i := 0 to n - 1 do
    Result.Items[i, i] := AValues[i];
end;

procedure TExpmTests.AssertNear(const ALabel : string; const AExpected, AActual : TDoubleMatrix;
  const ARelTolerance : double);
var
  x, y : integer;
  d, scale : double;
begin
  AssertEquals(ALabel + ': width', AExpected.Width, AActual.Width);
  AssertEquals(ALabel + ': height', AExpected.Height, AActual.Height);
  for x := 0 to AExpected.Width - 1 do
    for y := 0 to AExpected.Height - 1 do
    begin
      d := Abs(AExpected.Items[x, y] - AActual.Items[x, y]);
      scale := Abs(AExpected.Items[x, y]);
      if scale < 1.0 then
        scale := 1.0;
      AssertTrue(Format('%s: [%d,%d] expected %.15g got %.15g (diff %.3e, rel %.3e)',
        [ALabel, x, y, AExpected.Items[x, y], AActual.Items[x, y], d, d / scale]),
        d <= ARelTolerance * scale);
    end;
end;

{ expm(0) is the identity: no trace, no scaling, r = (I - 0)\(I + 0). }
procedure TExpmTests.TestZeroMatrixGivesIdentity;
var
  a, id, r : TDoubleMatrix;
begin
  a := TDoubleMatrix.Create(3, 3, 0);
  id := TDoubleMatrix.CreateEye(3);
  r := nil;
  try
    r := expm(a);
    AssertNear('expm(0)', id, r, 1e-14);
  finally
    r.Free; id.Free; a.Free;
  end;
end;

{ A diagonal matrix: expm is the diagonal of the element-wise exponentials.
  Trace 1.25 > 1, so the trace shift and its undo both run. }
procedure TExpmTests.TestDiagonalGivesExponentials;
var
  a, expected, r : TDoubleMatrix;
begin
  a := Diag([0.5, -1.25, 2.0]);
  expected := Diag([Exp(0.5), Exp(-1.25), Exp(2.0)]);
  r := nil;
  try
    r := expm(a);
    AssertNear('expm(diagonal)', expected, r, 1e-12);
  finally
    r.Free; expected.Free; a.Free;
  end;
end;

{ Trace 1/3 - strictly between 0 and 1. The trace shift and the `exp(tr)` undo
  must either both run or both not: `tr > 1` on EITHER guard leaves the result
  scaled by e^tr or e^-tr, which this case sees. }
procedure TExpmTests.TestSmallPositiveTraceIsShiftedAndRestored;
var
  a, expected, r : TDoubleMatrix;
begin
  a := Diag([0.5, 0.3, 0.2]);                 { trace 1.0, mean 1/3 }
  expected := Diag([Exp(0.5), Exp(0.3), Exp(0.2)]);
  r := nil;
  try
    r := expm(a);
    AssertNear('expm(small positive trace)', expected, r, 1e-12);
  finally
    r.Free; expected.Free; a.Free;
  end;
end;

{ Nilpotent: A^2 = [[0,0,1],[0,0,0],[0,0,0]], A^3 = 0, so expm(A) = I + A + A^2/2
  exactly - no exp() anywhere, a pure check of the Pade coefficients and the
  multiplication order. }
procedure TExpmTests.TestNilpotentTriangularIsExact;
var
  a, expected, r : TDoubleMatrix;
begin
  a := TDoubleMatrix.Create(3, 3, 0);
  a.Items[1, 0] := 1.0;                       { super-diagonal: row 0, col 1 }
  a.Items[2, 1] := 1.0;
  expected := TDoubleMatrix.Create(3, 3, 0);
  expected.Items[0, 0] := 1.0; expected.Items[1, 1] := 1.0; expected.Items[2, 2] := 1.0;
  expected.Items[1, 0] := 1.0; expected.Items[2, 1] := 1.0;
  expected.Items[2, 0] := 0.5;
  r := nil;
  try
    r := expm(a);
    AssertNear('expm(nilpotent)', expected, r, 1e-12);
  finally
    r.Free; expected.Free; a.Free;
  end;
end;

{ The rotation generator J = [[0,-t],[t,0]] has expm(J) = [[cos t, -sin t],
  [sin t, cos t]]. With t = 2 the norm is 2.83, so the scaling step takes
  s = 2 and the squaring loop runs twice - the loop bounds and the 2^-s scale
  are all observable here. }
procedure TExpmTests.TestRotationGeneratorIsExact;
const cT = 2.0;
var
  a, expected, r : TDoubleMatrix;
begin
  a := TDoubleMatrix.Create(2, 2, 0);
  a.Items[0, 1] := -cT;                       { row 0, col 1 = -t }
  a.Items[1, 0] := cT;                        { row 1, col 0 = +t }
  expected := TDoubleMatrix.Create(2, 2, 0);
  expected.Items[0, 0] := Cos(cT);
  expected.Items[1, 0] := Sin(cT);
  expected.Items[0, 1] := -Sin(cT);
  expected.Items[1, 1] := Cos(cT);
  r := nil;
  try
    r := expm(a);
    AssertNear('expm(rotation)', expected, r, 1e-12);
  finally
    r.Free; expected.Free; a.Free;
  end;
end;

{ [[a,b],[b,a]] has eigenvalues a+b and a-b, so expm is
  0.5*[[e1+e2, e1-e2],[e1-e2, e1+e2]] - a non-diagonal closed form that needs
  the off-diagonal terms of the Pade numerator and denominator. }
procedure TExpmTests.TestSymmetricTwoByTwoClosedForm;
const cA = 1.2; cB = 0.7;
var
  a, expected, r : TDoubleMatrix;
  e1, e2 : double;
begin
  e1 := Exp(cA + cB);
  e2 := Exp(cA - cB);
  a := TDoubleMatrix.Create(2, 2, 0);
  a.Items[0, 0] := cA; a.Items[1, 1] := cA;
  a.Items[1, 0] := cB; a.Items[0, 1] := cB;
  expected := TDoubleMatrix.Create(2, 2, 0);
  expected.Items[0, 0] := 0.5 * (e1 + e2);
  expected.Items[1, 1] := 0.5 * (e1 + e2);
  expected.Items[1, 0] := 0.5 * (e1 - e2);
  expected.Items[0, 1] := 0.5 * (e1 - e2);
  r := nil;
  try
    r := expm(a);
    AssertNear('expm(symmetric 2x2)', expected, r, 1e-12);
  finally
    r.Free; expected.Free; a.Free;
  end;
end;

{ The defining property: expm(A) * expm(-A) = I, for a non-symmetric A with a
  positive trace. }
procedure TExpmTests.TestInversePairMultipliesToIdentity;
var
  a, p, q, prod, id : TDoubleMatrix;
begin
  a := TDoubleMatrix.Create(3, 3, 0);
  a.Items[0, 0] := 0.3;  a.Items[1, 0] := -1.1; a.Items[2, 0] := 0.5;
  a.Items[0, 1] := 0.9;  a.Items[1, 1] := 0.2;  a.Items[2, 1] := -0.7;
  a.Items[0, 2] := -0.4; a.Items[1, 2] := 0.8;  a.Items[2, 2] := 1.3;
  id := TDoubleMatrix.CreateEye(3);
  p := nil; q := nil; prod := nil;
  try
    p := expm(a);
    q := expm(a.Scale(-1.0));
    prod := p.Mult(q);
    AssertNear('expm(A)*expm(-A)', id, prod, 1e-9);
  finally
    prod.Free; q.Free; p.Free; id.Free; a.Free;
  end;
end;

{ For tiny A the exponential is I + A to first order: |expm(A) - (I + A)| is
  O(|A|^2) ~ 1e-12 here. }
procedure TExpmTests.TestSmallMatrixIsFirstOrder;
var
  a, first, r, id : TDoubleMatrix;
begin
  a := TDoubleMatrix.Create(3, 3, 0);
  a.Items[0, 0] := 1e-7;  a.Items[1, 0] := 2e-7;  a.Items[2, 0] := 3e-7;
  a.Items[0, 1] := -1e-7; a.Items[1, 1] := 0;     a.Items[2, 1] := 4e-7;
  a.Items[0, 2] := 2e-7;  a.Items[1, 2] := -3e-7; a.Items[2, 2] := 1e-7;
  id := TDoubleMatrix.CreateEye(3);
  first := nil; r := nil;
  try
    first := a.Add(id);
    r := expm(a);
    AssertNear('expm(small) vs I+A', first, r, 1e-5);
  finally
    r.Free; first.Free; id.Free; a.Free;
  end;
end;

{ [[0, 1e12], [1e-12, 0]] squared is I, so expm is [[cosh 1, 1e12 sinh 1],
  [1e-12 sinh 1, cosh 1]]. The scaling step alone would take s = 40 and square
  40 times, losing every digit; balancing brings the off-diagonals to O(1)
  first, so this case is what makes both balancing calls observable. }
procedure TExpmTests.TestBalancedLargeDynamicRange;
var
  a, expected, r : TDoubleMatrix;
begin
  a := TDoubleMatrix.Create(2, 2, 0);
  a.Items[1, 0] := 1e12;                     { row 0, col 1 }
  a.Items[0, 1] := 1e-12;                    { row 1, col 0 }
  expected := TDoubleMatrix.Create(2, 2, 0);
  expected.Items[0, 0] := Cosh(1.0);
  expected.Items[1, 1] := Cosh(1.0);
  expected.Items[1, 0] := 1e12 * Sinh(1.0);
  expected.Items[0, 1] := 1e-12 * Sinh(1.0);
  r := nil;
  try
    r := expm(a);
    { measured 3.4e-8 relative on this case: the balanced 2^+-12 off-diagonals
      go through the 2^-s scaling and repeated squaring, which is where the
      digits go. 1e-6 leaves a 30x margin and still fails any wrong scaling. }
    AssertNear('expm(balanced)', expected, r, 1e-6);
  finally
    r.Free; expected.Free; a.Free;
  end;
end;

{ The IMatrix overload forwards to the TDoubleMatrix one. }
procedure TExpmTests.TestIMatrixOverloadMatches;
var
  r1 : TDoubleMatrix;
  ia, ir : IMatrix;
  v1, v2 : double;
begin
  { ia is the only owner of the input: TDoubleMatrix is reference counted once it
    is held through IMatrix, so the interface is released and nothing is Freed }
  ia := Diag([0.4, -0.6]);
  r1 := nil;
  try
    r1 := expm(ia.GetObjRef);
    ir := expm(ia);
    AssertEquals('width', ia.Width, ir.Width);
    v1 := r1.Items[0, 0];
    v2 := ir.Items[0, 0];
    AssertEquals('diagonal entry 0', v1, v2, 1e-15);
    v1 := r1.Items[1, 1];
    v2 := ir.Items[1, 1];
    AssertEquals('diagonal entry 1', v1, v2, 1e-15);
  finally
    ir := nil;
    ia := nil;
    r1.Free;
  end;
end;

initialization
  RegisterTest(TExpmTests);
end.
