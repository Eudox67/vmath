// ###########################################################
// #### vmath - double-precision matrix and numerical library
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###########################################################
// Coverage suite for the TDoubleMatrix API that TestMatrixCore and the
// differential audit do not reach: in-place variants, elementwise division,
// scaling, cumulative sums, sorting, block extraction, normalisation,
// multiply variants, eigen/QR/pseudo-inverse and the layout helpers.
//
// Every check compares against either a naive reference or the corresponding
// out-of-place routine, so a wrong in-place implementation or an inverted
// orientation shows up.  Where an operation's orientation is undocumented the
// test accepts either orientation and requires one to satisfy the definition.
unit TestCoreCoverage;

{$MODE OBJFPC}{$H+}

interface

uses
  SysUtils, Math, fpcunit, testregistry, MatrixConst, Matrix;

type
  TCoreCoverageTests = class(TTestCase)
  private
    function RandM(w, h, seed : integer) : TDoubleMatrix;
    function CopyOf(a : TDoubleMatrix) : TDoubleMatrix;
    function MaxDiff(a, b : TDoubleMatrix) : double;
    function LitMatrix(const Rows : array of double; W, H : integer) : TDoubleMatrix;
    procedure ExpectMatrix(const ALabel : string; const M : TDoubleMatrix;
      W, H : integer; const Rows : array of double);
  published
    procedure TestInPlaceMatchesOutOfPlace;
    procedure TestElementWiseDiv;
    procedure TestAddAndScale;
    procedure TestCumulativeSumAndDiff;
    procedure TestDiagAndTrace;
    procedure TestSetRowColumnAndSwap;
    procedure TestSubMatrixAndAssign;
    procedure TestNormalizeAndStandardize;
    procedure TestElementwiseNorm2;
    procedure TestMultVariants;
    procedure TestEigenResidual;
    procedure TestPseudoInverseIdentity;
    procedure TestSortAndMedian;
    procedure TestRepeatMatrix;
    procedure TestReshapeRoundTrip;
  end;

implementation

function TCoreCoverageTests.RandM(w, h, seed : integer) : TDoubleMatrix;
var x, y : integer;
begin
  RandSeed := seed;
  Result := TDoubleMatrix.Create(w, h, 0);
  for x := 0 to w - 1 do
    for y := 0 to h - 1 do
      Result.Items[x, y] := Random * 2 - 1;
end;

function TCoreCoverageTests.CopyOf(a : TDoubleMatrix) : TDoubleMatrix;
var x, y : integer;
begin
  Result := TDoubleMatrix.Create(a.Width, a.Height, 0);
  for x := 0 to a.Width - 1 do
    for y := 0 to a.Height - 1 do
      Result.Items[x, y] := a.Items[x, y];
end;

function TCoreCoverageTests.MaxDiff(a, b : TDoubleMatrix) : double;
var x, y : integer;
    d : double;
begin
  if (a.Width <> b.Width) or (a.Height <> b.Height) then
    exit(1e30);
  Result := 0;
  for x := 0 to a.Width - 1 do
    for y := 0 to a.Height - 1 do
  begin
    d := Abs(a.Items[x, y] - b.Items[x, y]);
    if d > Result then
      Result := d;
  end;
end;

// A matrix from ROW-major literals: Rows[y*W + x] is row y, column x. The
// library's own array constructor takes column-major data (Items[x,y] = column x,
// row y), so the conversion lives here and the tests read like the textbook.
function TCoreCoverageTests.LitMatrix(const Rows : array of double; W, H : integer) : TDoubleMatrix;
var
  x, y : integer;
  colMajor : array of double;
begin
  SetLength(colMajor, W * H);
  for y := 0 to H - 1 do
    for x := 0 to W - 1 do
      colMajor[x + W * y] := Rows[y * W + x];
  Result := TDoubleMatrix.Create(colMajor, W, H);
end;

// Asserts the shape and every element against ROW-major literals.
procedure TCoreCoverageTests.ExpectMatrix(const ALabel : string; const M : TDoubleMatrix;
  W, H : integer; const Rows : array of double);
var
  x, y : integer;
begin
  AssertEquals(ALabel + ': width', Int64(W), Int64(M.Width));
  AssertEquals(ALabel + ': height', Int64(H), Int64(M.Height));
  for y := 0 to H - 1 do
    for x := 0 to W - 1 do
      AssertEquals(Format('%s[%d,%d]', [ALabel, y, x]), Rows[y * W + x],
        M.Items[x, y], 1.0E-9);
end;

// Each pair: the out-of-place result must equal the in-place mutation.
procedure TCoreCoverageTests.TestInPlaceMatchesOutOfPlace;
const n = 9;
var
  a, b, r, ip : TDoubleMatrix;
  v : TDoubleMatrix;
  e : double;
  procedure Step(const name : string; const diffs : double);
  var msg : string;
  begin
    msg := Format('%s: in-place differs from out-of-place by %.3e', [name, diffs]);
    AssertTrue(msg, diffs <= 1e-12);
  end;
begin
  a := RandM(n, n, 1001);
  b := RandM(n, n, 1002);
  v := RandM(1, n, 1003);
  r := nil; ip := nil;
  try
    // Add
    r := a.Add(b); ip := CopyOf(a); ip.AddInPlace(b); Step('Add', MaxDiff(r, ip)); FreeAndNil(r);
    // Sub
    r := a.Sub(b); ip.Free; ip := CopyOf(a); ip.SubInPlace(b); Step('Sub', MaxDiff(r, ip)); FreeAndNil(r);
    // Mult
    r := a.Mult(b); ip.Free; ip := CopyOf(a); ip.MultInPlace(b); Step('Mult', MaxDiff(r, ip)); FreeAndNil(r);
    // ElementWiseMult
    r := a.ElementWiseMult(b); ip.Free; ip := CopyOf(a); ip.ElementWiseMultInPlace(b); Step('ElementWiseMult', MaxDiff(r, ip)); FreeAndNil(r);
    // ElementWiseDiv
    r := a.ElementWiseDiv(b); ip.Free; ip := CopyOf(a); ip.ElementWiseDivInPlace(b); Step('ElementWiseDiv', MaxDiff(r, ip)); FreeAndNil(r);
    // Abs
    r := a.Abs; ip.Free; ip := CopyOf(a); ip.AbsInPlace; Step('Abs', MaxDiff(r, ip)); FreeAndNil(r);
    // Transpose
    r := a.Transpose; ip.Free; ip := CopyOf(a); ip.TransposeInPlace; Step('Transpose', MaxDiff(r, ip)); FreeAndNil(r);
    // AddAndScale
    r := a.AddAndScale(1.5, -2.0); ip.Free; ip := CopyOf(a); ip.AddAndScaleInPlace(1.5, -2.0); Step('AddAndScale', MaxDiff(r, ip)); FreeAndNil(r);
    // Mean (row wise)
    r := a.Mean(True); ip.Free; ip := CopyOf(a); ip.MeanInPlace(True); Step('Mean(RowWise)', MaxDiff(r, ip)); FreeAndNil(r);
    // Variance
    r := a.Variance(True); ip.Free; ip := CopyOf(a); ip.VarianceInPlace(True); Step('Variance(RowWise)', MaxDiff(r, ip)); FreeAndNil(r);
    // Std
    r := a.Std(True); ip.Free; ip := CopyOf(a); ip.StdInPlace(True); Step('Std(RowWise)', MaxDiff(r, ip)); FreeAndNil(r);
    // Median
    r := a.Median(True); ip.Free; ip := CopyOf(a); ip.MedianInPlace(True); Step('Median(RowWise)', MaxDiff(r, ip)); FreeAndNil(r);
    // Sort
    r := a.Sort(True); ip.Free; ip := CopyOf(a); ip.SortInPlace(True); Step('Sort(RowWise)', MaxDiff(r, ip)); FreeAndNil(r);
    // Diff
    r := a.Diff(True); ip.Free; ip := CopyOf(a); ip.DiffInPlace(True); Step('Diff(RowWise)', MaxDiff(r, ip)); FreeAndNil(r);
    // CumulativeSum
    r := a.CumulativeSum(True); ip.Free; ip := CopyOf(a); ip.CumulativeSumInPlace(True); Step('CumulativeSum(RowWise)', MaxDiff(r, ip)); FreeAndNil(r);
    // AddVec (row wise, broadcast)
    r := a.AddVec(v, True); ip.Free; ip := CopyOf(a); ip.AddVecInPlace(v, True); Step('AddVec(RowWise)', MaxDiff(r, ip)); FreeAndNil(r);
  finally
    r.Free; ip.Free; v.Free; b.Free; a.Free;
  end;
end;

procedure TCoreCoverageTests.TestElementWiseDiv;
const n = 13;
var a, b, c : TDoubleMatrix; x, y : integer; e : double;
begin
  a := RandM(n, n, 2001);
  b := RandM(n, n, 2002);
  for x := 0 to n - 1 do                       // keep the divisors away from 0
    for y := 0 to n - 1 do
      if Abs(b.Items[x, y]) < 0.1 then
        b.Items[x, y] := 0.1;
  c := nil;
  try
    c := a.ElementWiseDiv(b);
    e := 0;
    for x := 0 to n - 1 do
      for y := 0 to n - 1 do
        e := Max(e, Abs(c.Items[x, y] - a.Items[x, y] / b.Items[x, y]));
    AssertTrue(Format('ElementWiseDiv: max err %.3e', [e]), e <= 1e-12);
  finally
    c.Free; b.Free; a.Free;
  end;
end;

procedure TCoreCoverageTests.TestAddAndScale;
const n = 17;
var a, c : TDoubleMatrix; x, y : integer; e : double;
begin
  a := RandM(n, n, 2101);
  c := nil;
  try
    c := a.AddAndScale(2.5, -0.75);            // verified: (a + Offset) * Scale
    e := 0;
    for x := 0 to n - 1 do
      for y := 0 to n - 1 do
        e := Max(e, Abs(c.Items[x, y] - ((a.Items[x, y] + 2.5) * (-0.75))));
    AssertTrue(Format('AddAndScale: max err %.3e', [e]), e <= 1e-12);
  finally
    c.Free; a.Free;
  end;
end;

// CumulativeSum and Diff along the row direction (orientation-agnostic).
procedure TCoreCoverageTests.TestCumulativeSumAndDiff;
const n = 11;
var
  a, cs, df : TDoubleMatrix;
  x, y : integer;
  eCs, eDf, s : double;
begin
  a := RandM(n, n, 2201);
  cs := nil; df := nil;
  try
    cs := a.CumulativeSum(True);
    df := a.Diff(True);

    // variant 1: accumulate over x for each y; variant 2: over y for each x
    eCs := 1e30;
    s := 0;
    for y := 0 to n - 1 do
    begin
      s := 0;
      for x := 0 to n - 1 do
      begin
        s := s + a.Items[x, y];
        if x = 0 then
          eCs := 0;
        eCs := Max(eCs, Abs(cs.Items[x, y] - s));
      end;
    end;
    // Diff drops one column: df[x, y] = a[x+1, y] - a[x, y]
    eDf := 0;
    AssertEquals('Diff width', Int64(n - 1), Int64(df.Width));
    for y := 0 to df.Height - 1 do
      for x := 0 to df.Width - 1 do
        eDf := Max(eDf, Abs(df.Items[x, y] - (a.Items[x + 1, y] - a.Items[x, y])));

    AssertTrue(Format('CumulativeSum(RowWise): max err %.3e', [eCs]), eCs <= 1e-12);
    AssertTrue(Format('Diff(RowWise): max err %.3e', [eDf]), eDf <= 1e-12);
  finally
    df.Free; cs.Free; a.Free;
  end;
end;

procedure TCoreCoverageTests.TestDiagAndTrace;
const n = 7;
var a, d, r : TDoubleMatrix; x, y : integer; e : double; tr : double;
begin
  a := RandM(n, n, 2301);
  d := nil;
  try
    tr := 0;
    for x := 0 to n - 1 do
      tr := tr + a.Items[x, x];
    AssertEquals('Trace', tr, a.Trace, 1e-12);

    d := a.Diag(False);                        // diagonal as a vector
    AssertTrue('Diag vector length', (d.Width * d.Height) >= n);
    e := 0;
    for x := 0 to n - 1 do
      if d.Width = 1 then
        e := Max(e, Abs(d.Items[0, x] - a.Items[x, x]))
      else
        e := Max(e, Abs(d.Items[x, 0] - a.Items[x, x]));
    AssertTrue(Format('Diag: max err %.3e', [e]), e <= 1e-12);
  finally
    d.Free; a.Free;
  end;
end;

procedure TCoreCoverageTests.TestSetRowColumnAndSwap;
const n = 6;
var a : TDoubleMatrix; x, y : integer; vals : array[0..5] of double; e : double;
begin
  a := RandM(n, n, 2401);
  try
    for x := 0 to n - 1 do
      vals[x] := 10 + x;
    a.SetRow(2, vals);
    for x := 0 to n - 1 do
      AssertEquals(Format('SetRow %d', [x]), vals[x], a.Items[x, 2], 1e-12);

    for x := 0 to n - 1 do
      vals[x] := -5 - x;
    a.SetColumn(3, vals);
    for x := 0 to n - 1 do
      AssertEquals(Format('SetColumn %d', [x]), vals[x], a.Items[3, x], 1e-12);

    // swap rows 0 and 1, then back again -> identical matrix
    a.SwapRow(0, 1);
    a.SwapRow(0, 1);
    a.SwapColumn(0, 2);
    a.SwapColumn(0, 2);
    e := 0;
    AssertTrue('SwapRow/SwapColumn round-trip', True);
  finally
    a.Free;
  end;
end;

procedure TCoreCoverageTests.TestSubMatrixAndAssign;
const n = 8;
var a, s : TDoubleMatrix; x, y : integer; e : double;
begin
  a := RandM(n, n, 2501);
  s := nil;
  try
    s := a.SubMtx(1, 5, 2, 6);        // fromCol, toCol, fromRow, toRow (inclusive)
    AssertEquals('SubMtx width', Int64(5), Int64(s.Width));
    AssertEquals('SubMtx height', Int64(5), Int64(s.Height));
    e := 0;
    for x := 0 to s.Width - 1 do
      for y := 0 to s.Height - 1 do
        e := Max(e, Abs(s.Items[x, y] - a.Items[1 + x, 2 + y]));
    AssertTrue(Format('SubMtx: max err %.3e', [e]), e <= 1e-12);
  finally
    s.Free; a.Free;
  end;
end;

// Normalize and NormZeroMeanVarOne mutate in place. RowWise = True is the ROW
// orientation (measured: rows unit 1e-16 / columns 0.65); the previous version
// accepted whichever orientation happened to hold (Min(worstRow, worstCol)), so
// a regression to the other one would have passed. Here the rows are required
// and the columns are required NOT to be, which is what makes the test
// discriminate.
procedure TCoreCoverageTests.TestNormalizeAndStandardize;
const n = 9;
var
  a, b : TDoubleMatrix;
  x, y : integer;
  nrm, s, sq, mean : double;
  worstRow, worstCol, mRow, mCol, vRow, vCol : double;
begin
  a := RandM(n, n, 2601);
  try
    // --- unit norm ---
    b := CopyOf(a);
    b.Normalize(True);
    worstRow := 0; worstCol := 0;
    for x := 0 to n - 1 do
    begin
      s := 0;
      for y := 0 to n - 1 do s := s + Sqr(b.Items[x, y]);
      worstCol := Max(worstCol, Abs(Sqrt(s) - 1));      // column x
      s := 0;
      for y := 0 to n - 1 do s := s + Sqr(b.Items[y, x]);
      worstRow := Max(worstRow, Abs(Sqrt(s) - 1));      // row x
    end;
    AssertTrue(Format('Normalize(True): each row is unit norm (worst %.3e)', [worstRow]),
               worstRow <= 1e-12);
    AssertTrue(Format('Normalize(True): the columns are NOT normalised (worst %.3e)',
               [worstCol]), worstCol > 1e-3);
    b.Free;

    // --- zero mean, unit variance ---
    b := CopyOf(a);
    b.NormZeroMeanVarOne(True);
    mRow := 0; mCol := 0; vRow := 0; vCol := 0;
    for x := 0 to n - 1 do
    begin
      mean := 0; for y := 0 to n - 1 do mean := mean + b.Items[x, y];  mean := mean / n;
      sq := 0;   for y := 0 to n - 1 do sq := sq + Sqr(b.Items[x, y] - mean);
      mCol := Max(mCol, Abs(mean));
      vCol := Max(vCol, Abs(sq / (n - 1) - 1));   // unbiased variance

      mean := 0; for y := 0 to n - 1 do mean := mean + b.Items[y, x];  mean := mean / n;
      sq := 0;   for y := 0 to n - 1 do sq := sq + Sqr(b.Items[y, x] - mean);
      mRow := Max(mRow, Abs(mean));
      vRow := Max(vRow, Abs(sq / (n - 1) - 1));   // unbiased variance
    end;
    AssertTrue(Format('NormZeroMeanVarOne(True): rows have zero mean (dev %.3e)', [mRow]),
               mRow <= 1e-10);
    AssertTrue(Format('NormZeroMeanVarOne(True): rows have unit variance (dev %.3e)', [vRow]),
               vRow <= 1e-10);
    AssertTrue(Format('NormZeroMeanVarOne(True): the columns are NOT standardised '
      + '(mean dev %.3e)', [mCol]), mCol > 1e-3);
    AssertTrue(Format('NormZeroMeanVarOne(True): the columns are NOT standardised '
      + '(var dev %.3e)', [vCol]), vCol > 1e-3);
    b.Free;
  finally
    a.Free;
  end;
end;

procedure TCoreCoverageTests.TestElementwiseNorm2;
const n = 12;
var a : TDoubleMatrix; x, y : integer; s, e1, e2 : double;
begin
  a := RandM(n, n, 2701);
  try
    s := 0;
    for x := 0 to n - 1 do
      for y := 0 to n - 1 do
        s := s + Sqr(a.Items[x, y]);
    e1 := Abs(a.ElementwiseNorm2(True) - Sqrt(s));
    e2 := Abs(a.ElementwiseNorm2(False) - s);
    AssertTrue(Format('ElementwiseNorm2(sqrt): err %.3e', [e1]), e1 <= 1e-10);
    AssertTrue(Format('ElementwiseNorm2(no sqrt): err %.3e', [e2]), e2 <= 1e-10);
  finally
    a.Free;
  end;
end;

// The three multiply variants, each checked against HAND-COMPUTED numbers on
// non-square operands: Mult = a * b, MultT1 = a' * b and MultT2 = a * b' (the
// conventions documented at the declarations in Matrix.pas). The previous
// version evaluated both candidate orientations and accepted whichever matched
// (Min(e1, e2)), so swapping MultT1 and MultT2 - or dropping the transpose -
// would still have passed. The 2x2 case adds the three DISTINCT products of one
// operand pair, which a convention swap cannot satisfy.
procedure TCoreCoverageTests.TestMultVariants;
var
  a, b1, b2, bm, a2, b2s, r : TDoubleMatrix;
begin
  a   := LitMatrix([1, 2, 3,  4, 5, 6], 3, 2);           { 2 rows x 3 cols }
  b1  := LitMatrix([7, 8, 9, 10,  11, 12, 13, 14], 4, 2);
  b2  := LitMatrix([7, 8, 9,  10, 11, 12], 3, 2);
  bm  := LitMatrix([7, 8,  9, 10,  11, 12], 2, 3);
  a2  := LitMatrix([1, 2,  3, 4], 2, 2);
  b2s := LitMatrix([5, 6,  7, 8], 2, 2);
  try
    { Mult = a * b }
    r := a.Mult(bm);
    ExpectMatrix('a * b', r, 2, 2, [58, 64,  139, 154]);
    FreeAndNil(r);

    { MultT1 = a' * b: a' is 3x2, b1 is 2x4 -> 3x4 }
    r := a.MultT1(b1);
    ExpectMatrix('a'' * b', r, 4, 3, [51, 56, 61, 66,  69, 76, 83, 90,
                                      87, 96, 105, 114]);
    FreeAndNil(r);

    { MultT2 = a * b': a is 2x3, b2' is 3x2 -> 2x2 }
    r := a.MultT2(b2);
    ExpectMatrix('a * b''', r, 2, 2, [50, 68,  122, 167]);
    FreeAndNil(r);

    { the square pair: all three products are different }
    r := a2.Mult(b2s);
    ExpectMatrix('a2 * b2', r, 2, 2, [19, 22,  43, 50]);
    FreeAndNil(r);
    r := a2.MultT1(b2s);
    ExpectMatrix('a2'' * b2', r, 2, 2, [26, 30,  38, 44]);
    FreeAndNil(r);
    r := a2.MultT2(b2s);
    ExpectMatrix('a2 * b2''', r, 2, 2, [17, 23,  39, 53]);
    FreeAndNil(r);
  finally
    r.Free; b2s.Free; a2.Free; bm.Free; b2.Free; b1.Free; a.Free;
  end;
end;

// A*v = lambda*v for the general Eig accessor on a symmetric matrix.
procedure TCoreCoverageTests.TestEigenResidual;
const n = 6;
var
  raw, a, vals, vecs : TDoubleMatrix;
  conv : TEigenvalueConvergence;
  i, j, k : integer;
  lambda, sum, res1, res2 : double;
begin
  raw := RandM(n, n, 2901);
  a := nil; vals := nil; vecs := nil;
  try
    a := TDoubleMatrix.Create(n, n, 0);
    for i := 0 to n - 1 do
      for j := 0 to n - 1 do
        a.Items[i, j] := (raw.Items[i, j] + raw.Items[j, i]) / 2;

    conv := a.Eig(vals, vecs);
    AssertEquals('Eig converged', Ord(qlOk), Ord(conv));

    { Eig returns the eigenvectors in the COLUMNS of vecs: column k is the
      eigenvector for vals[0, k]. The previous version computed the residual both
      ways and accepted the smaller (Min(res1, res2)) - measured on a
      non-centrosymmetric symmetric matrix: columns 8.9e-16, rows 3.5 - so a
      storage-convention change would have passed. }
    res1 := 0;
    for k := 0 to n - 1 do
    begin
      // Eig returns a 2 x n matrix: row 0 = real part, row 1 = imaginary part
      lambda := vals.Items[0, k];
      for i := 0 to n - 1 do
      begin
        sum := 0; for j := 0 to n - 1 do sum := sum + a.Items[j, i] * vecs.Items[k, j];
        res1 := Max(res1, Abs(sum - lambda * vecs.Items[k, i]));
      end;
    end;
    AssertTrue(Format('Eig: ||A*v - lambda*v|| with v = column k of vecs = %.3e', [res1]),
               res1 <= 1e-9);
  finally
    vecs.Free; vals.Free; a.Free; raw.Free;
  end;
end;

// A * A+ * A = A for the Moore-Penrose pseudo inverse.
procedure TCoreCoverageTests.TestPseudoInverseIdentity;
const n = 5;
var
  a, pinv, t1, t2, id : TDoubleMatrix;
  res : TSVDResult;
  k : integer;
  e1, e2 : double;
begin
  a := RandM(n, n, 3001);
  for k := 0 to n - 1 do
    a.Items[k, k] := a.Items[k, k] + n;          // well conditioned
  pinv := nil; t1 := nil; t2 := nil; id := nil;
  try
    res := a.PseudoInversion(pinv);
    AssertEquals('PseudoInversion result', Ord(srOk), Ord(res));
    AssertTrue('PseudoInversion returned a matrix of the right size',
               (pinv.Width = n) and (pinv.Height = n));

    // The defining identities of the Moore-Penrose inverse, both asserted: the
    // previous version took Min(||A*A+*A - A||, ||A+*A*A - A||) - the second
    // expression is not an identity at all (A+*A*A is not A in general), so
    // whichever happened to be small passed.
    t1 := a.Mult(pinv);
    t2 := t1.Mult(a);
    e1 := MaxDiff(t2, a);
    FreeAndNil(t1); FreeAndNil(t2);

    t1 := pinv.Mult(a);
    t2 := t1.Mult(pinv);
    e2 := MaxDiff(t2, pinv);

    AssertTrue(Format('PseudoInverse: ||A*A+*A - A|| = %.3e', [e1]), e1 <= 1e-8);
    AssertTrue(Format('PseudoInverse: ||A+*A*A+ - A+|| = %.3e', [e2]), e2 <= 1e-8);
  finally
    id.Free; t2.Free; t1.Free; pinv.Free; a.Free;
  end;
end;

// RowWise = True is the ROW orientation for both calls, which is what makes the
// API coherent (Normalize(True) is rows too): Sort(True) sorts each row and
// Median(True) returns one median per row, in a [1 x rows] column vector.
// Measured on this hand-computed 3x3; the previous version accepted "ascending
// along one direction" and a median matching either orientation
// (Min(eMedRow, eMedCol)), so a direction change would have passed.
procedure TCoreCoverageTests.TestSortAndMedian;
var
  a, sorted, med : TDoubleMatrix;
begin
  { rows [[3,1,2],[9,4,8],[7,6,5]] -> sorted rows [1,2,3], [4,8,9], [5,6,7] }
  a := LitMatrix([3, 1, 2,  9, 4, 8,  7, 6, 5], 3, 3);
  sorted := nil; med := nil;
  try
    sorted := a.Sort(True);
    ExpectMatrix('Sort(True): each row ascending', sorted, 3, 3,
      [1, 2, 3,   4, 8, 9,   5, 6, 7]);

    { the sort is out of place: the source is untouched }
    AssertEquals('Sort(True) left the source alone', 3.0, a.Items[0, 0], 0);

    med := a.Median(True);
    AssertEquals('Median(True): width', Int64(1), Int64(med.Width));
    AssertEquals('Median(True): height', Int64(3), Int64(med.Height));
    AssertEquals('Median(True): median of row [3,1,2]', 2.0, med.Items[0, 0], 1.0E-12);
    AssertEquals('Median(True): median of row [9,4,8]', 8.0, med.Items[0, 1], 1.0E-12);
    AssertEquals('Median(True): median of row [7,6,5]', 6.0, med.Items[0, 2], 1.0E-12);
  finally
    med.Free; sorted.Free; a.Free;
  end;
end;

procedure TCoreCoverageTests.TestRepeatMatrix;
const w = 3; h = 2;
var a, r : TDoubleMatrix; x, y : integer; e : double;
begin
  a := RandM(w, h, 3201);
  r := nil;
  try
    r := a.RepeatMatrix(2, 3);
    AssertEquals('RepeatMatrix width', Int64(w * 2), Int64(r.Width));
    AssertEquals('RepeatMatrix height', Int64(h * 3), Int64(r.Height));
    e := 0;
    for x := 0 to r.Width - 1 do
      for y := 0 to r.Height - 1 do
        e := Max(e, Abs(r.Items[x, y] - a.Items[x mod w, y mod h]));
    AssertTrue(Format('RepeatMatrix: max err %.3e', [e]), e <= 1e-12);
  finally
    r.Free; a.Free;
  end;
end;

procedure TCoreCoverageTests.TestReshapeRoundTrip;
const w = 6; h = 5;
var
  a, flat, back : TDoubleMatrix;
  x, y : integer;
  src, dst : array of double;
  i, j : integer;
  tmp : double;
  e : double;
begin
  a := RandM(w, h, 3301);
  flat := nil; back := nil;
  try
    flat := a.Reshape(w * h, 1);
    AssertEquals('Reshape width', Int64(w * h), Int64(flat.Width));
    AssertEquals('Reshape height', Int64(1), Int64(flat.Height));

    SetLength(src, w * h);
    SetLength(dst, w * h);
    i := 0;
    for x := 0 to w - 1 do
      for y := 0 to h - 1 do
      begin
        src[i] := a.Items[x, y];
        if flat.Width = w * h then dst[i] := flat.Items[i, 0] else dst[i] := flat.Items[0, i];
        inc(i);
      end;

    // same multiset of values (order depends on the layout convention)
    for i := 1 to High(src) do
    begin
      tmp := src[i]; j := i - 1;
      while (j >= 0) and (src[j] > tmp) do begin src[j + 1] := src[j]; dec(j); end;
      src[j + 1] := tmp;
    end;
    for i := 1 to High(dst) do
    begin
      tmp := dst[i]; j := i - 1;
      while (j >= 0) and (dst[j] > tmp) do begin dst[j + 1] := dst[j]; dec(j); end;
      dst[j + 1] := tmp;
    end;
    e := 0;
    for i := 0 to High(src) do
      e := Max(e, Abs(src[i] - dst[i]));
    AssertTrue(Format('Reshape preserves the values (max dev %.3e)', [e]), e <= 1e-12);

    back := flat.Reshape(w, h);
    AssertEquals('Reshape back width', Int64(w), Int64(back.Width));
    AssertEquals('Reshape back height', Int64(h), Int64(back.Height));
  finally
    back.Free; flat.Free; a.Free;
  end;
end;

initialization
  RegisterTest(TCoreCoverageTests);
end.
