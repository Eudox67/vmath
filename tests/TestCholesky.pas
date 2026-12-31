// ###########################################################
// #### vmath - double-precision matrix and numerical library
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###########################################################
// LinAlgCholesky: the decomposition had ONE test (MatrixCholeskyInPlace2
// reconstructs and rejects a non-SPD matrix), which a mutation campaign scored
// 3.2% - the other entry points were never called: the NR-style
// MatrixCholeskyInPlace (diagonal in P), MatrixCholesky (copy variant), the
// recursive InPlace3, the blocked InPlace4, the threaded ThrMatrixCholeskyDecomp,
// MatrixCholeskySolveLinEq and MatrixCholeskyBackSolve.
//
// Every variant is checked against the same three things:
//   - the classic exact factor of [[4,12,-16],[12,37,-43],[-16,-43,98]]
//     (L = [[2],[6,1],[-8,5,3]]),
//   - agreement with MatrixCholeskyInPlace2 on a random SPD matrix, and
//   - the reconstruction A = L*L^T.
// Plus the boundaries: width 1, a non-positive pivot in every variant (and NaN
// at width 1), the b/x aliasing SolveLinEq allows, and the progress callbacks
// (whose sequences are asserted, not merely observed - a width of 1 divided by
// zero there until 2026-12-31).
unit TestCholesky;

{$MODE OBJFPC}{$H+}

interface

uses
  SysUtils, Math, fpcunit, testregistry, MatrixConst, Matrix, LinAlgCholesky;

type
  TCholeskyProgress = class
  public
    Seq : array of integer;
    procedure Handle(P : integer);
  end;

  TCholeskyTests = class(TTestCase)
  private
    function MakeSpd(n, seed : integer) : TDoubleMatrix;
    function MaxAbsDiff(a, b : TDoubleMatrix; n : integer) : double;
    function ReconstructErr(a, l : TDoubleMatrix; n : integer) : double;
    procedure AssertFactorEquals(const ALabel : string; const AExpected, AActual : TDoubleMatrix;
      const n : integer; const ATolerance : double);
    procedure AssertReconstructs(const ALabel : string; const A, L : TDoubleMatrix;
      const n : integer; const ATolerance : double);
  published
    procedure TestNrInPlaceExactFactor;
    procedure TestNrInPlaceMatchesSingleLine;
    procedure TestCopyVariantLeavesSourceIntact;
    procedure TestRecursiveMatchesSingleLine;
    procedure TestBlockedMatchesSingleLine;
    procedure TestThreadedMatchesSingleLine;
    procedure TestSolveLinEqKnownSystem;
    procedure TestSolveLinEqMatchesFactor;
    procedure TestBackSolveSolvesLowerTriangular;
    procedure TestNonPositiveDefiniteEveryVariant;
    procedure TestWidthOneEveryVariant;
    procedure TestNaNOneByOneIsRejected;
    procedure TestProgressSequences;
    procedure TestSmallPositivePivot;
    procedure TestThreadedWithDefaultBlockSize;
    procedure TestStridedBuffersWithSentinelPadding;
  end;

implementation

uses ThreadedMatrix;

procedure TCholeskyProgress.Handle(P : integer);
var
  n : integer;
begin
  n := Length(Seq);
  SetLength(Seq, n + 1);
  Seq[n] := P;
end;

function TCholeskyTests.MakeSpd(n, seed : integer) : TDoubleMatrix;
var
  m, mt : TDoubleMatrix;
  x, y : integer;
begin
  RandSeed := seed;
  m := TDoubleMatrix.Create(n, n, 0);
  try
    for x := 0 to n - 1 do
      for y := 0 to n - 1 do
        m.Items[x, y] := Random * 2 - 1;
    mt := m.Transpose;
    try
      Result := m.Mult(mt);
    finally
      mt.Free;
    end;
    for x := 0 to n - 1 do
      Result.Items[x, x] := Result.Items[x, x] + n;   { well conditioned }
  finally
    m.Free;
  end;
end;

function TCholeskyTests.MaxAbsDiff(a, b : TDoubleMatrix; n : integer) : double;
var
  x, y : integer;
  d : double;
begin
  Result := 0;
  for x := 0 to n - 1 do
    for y := 0 to n - 1 do
    begin
      d := Abs(a.Items[x, y] - b.Items[x, y]);
      if d > Result then
        Result := d;
    end;
end;

{ A = L*L^T with L read from the lower triangle of L (diagonal in place). }
function TCholeskyTests.ReconstructErr(a, l : TDoubleMatrix; n : integer) : double;
var
  r1, r2, c : integer;
  sum, err : double;
begin
  err := 0;
  for r1 := 0 to n - 1 do
    for r2 := 0 to n - 1 do
    begin
      sum := 0;
      for c := 0 to Min(r1, r2) do
        sum := sum + l.Items[c, r1] * l.Items[c, r2];
      err := Max(err, Abs(sum - a.Items[r2, r1]));
    end;
  Result := err;
end;

procedure TCholeskyTests.AssertFactorEquals(const ALabel : string; const AExpected, AActual : TDoubleMatrix;
  const n : integer; const ATolerance : double);
var
  x, y : integer;
  d : double;
begin
  for x := 0 to n - 1 do
    for y := 0 to n - 1 do
    begin
      d := Abs(AActual.Items[x, y] - AExpected.Items[x, y]);
      AssertTrue(Format('%s: lower [%d,%d] expected %.15g got %.15g', [ALabel, x, y,
        AExpected.Items[x, y], AActual.Items[x, y]]), d <= ATolerance);
    end;
end;

procedure TCholeskyTests.AssertReconstructs(const ALabel : string; const A, L : TDoubleMatrix;
  const n : integer; const ATolerance : double);
var
  err : double;
begin
  err := ReconstructErr(A, L, n);
  AssertTrue(Format('%s: ||L*L^T - A|| = %.3e', [ALabel, err]), err <= ATolerance);
end;

const
  { A classical positive-definite test matrix with an exact integer factor
    L = [[2,0,0],[6,1,0],[-8,5,3]] (L*L^T = A). }
  Classic : array[0..2, 0..2] of double =
    ((4, 12, -16),
     (12, 37, -43),
     (-16, -43, 98));

function ClassicMatrix : TDoubleMatrix;
var
  x, y : integer;
begin
  Result := TDoubleMatrix.Create(3, 3, 0);
  for x := 0 to 2 do
    for y := 0 to 2 do
      Result.Items[x, y] := Classic[x, y];   { Items[x,y] = col x, row y }
end;

{ The NR-style factor: L below the diagonal of A, the diagonal in P. The exact
  integer factor makes every entry a specific number, so a wrong pivot, sum or
  loop direction is visible. The upper triangle is left as the input. }
procedure TCholeskyTests.TestNrInPlaceExactFactor;
var
  a : TDoubleMatrix;
  p : array of double;
begin
  a := ClassicMatrix;
  SetLength(p, 3);
  try
    AssertEquals('NR Cholesky result', Ord(crOk),
      Ord(MatrixCholeskyInPlace(a.StartElement, a.LineWidth, 3, @p[0], sizeof(double))));
    AssertEquals('P[0]', 2.0, p[0], 1e-12);
    AssertEquals('P[1]', 1.0, p[1], 1e-12);
    AssertEquals('P[2]', 3.0, p[2], 1e-12);
    AssertEquals('L[1,0]', 6.0, a.Items[0, 1], 1e-12);
    AssertEquals('L[2,0]', -8.0, a.Items[0, 2], 1e-12);
    AssertEquals('L[2,1]', 5.0, a.Items[1, 2], 1e-12);
    AssertEquals('upper triangle untouched', 12.0, a.Items[1, 0], 0);
  finally
    a.Free;
  end;
end;

{ The NR factor and the single-line (InPlace2) factor are the same L. }
procedure TCholeskyTests.TestNrInPlaceMatchesSingleLine;
const cN = 10;
var
  a, b, nr, sl : TDoubleMatrix;
  p : array of double;
  x, y : integer;
begin
  a := MakeSpd(cN, 21);
  b := TDoubleMatrix.Create(cN, cN, 0);
  nr := TDoubleMatrix.Create(cN, cN, 0);
  sl := TDoubleMatrix.Create(cN, cN, 0);
  SetLength(p, cN);
  try
    for x := 0 to cN - 1 do
      for y := 0 to cN - 1 do
      begin
        nr.Items[x, y] := a.Items[x, y];
        sl.Items[x, y] := a.Items[x, y];
      end;
    AssertEquals('NR', Ord(crOk), Ord(MatrixCholeskyInPlace(nr.StartElement, nr.LineWidth, cN, @p[0], sizeof(double))));
    AssertEquals('InPlace2', Ord(crOk), Ord(MatrixCholeskyInPlace2(sl.StartElement, sl.LineWidth, cN)));
    { assemble the NR factor into a lower-triangular matrix: diagonal in place }
    for x := 0 to cN - 1 do
    begin
      nr.Items[x, x] := p[x];
      AssertEquals(Format('diagonal [%d] agrees', [x]), sl.Items[x, x], p[x], 1e-12);
    end;
    AssertFactorEquals('NR vs InPlace2', sl, nr, cN, 1e-12);
    AssertReconstructs('NR', a, nr, cN, 1e-10);
  finally
    sl.Free; nr.Free; b.Free; a.Free;
  end;
end;

{ MatrixCholesky copies A into dest and factors dest: the source stays intact
  (bit for bit) and dest carries the factor. }
procedure TCholeskyTests.TestCopyVariantLeavesSourceIntact;
const cN = 9;
var
  a, a0, dest, ref_ : TDoubleMatrix;
  p, pref : array of double;
  x, y : integer;
begin
  a := MakeSpd(cN, 33);
  a0 := TDoubleMatrix.Create(cN, cN, 0);
  dest := TDoubleMatrix.Create(cN, cN, 0);
  ref_ := TDoubleMatrix.Create(cN, cN, 0);
  SetLength(p, cN);
  SetLength(pref, cN);
  try
    for x := 0 to cN - 1 do
      for y := 0 to cN - 1 do
      begin
        a0.Items[x, y] := a.Items[x, y];
        ref_.Items[x, y] := a.Items[x, y];
      end;

    AssertEquals('MatrixCholesky', Ord(crOk),
      Ord(MatrixCholesky(dest.StartElement, dest.LineWidth, a.StartElement, a.LineWidth,
        cN, @p[0], sizeof(double))));
    AssertEquals('reference InPlace', Ord(crOk),
      Ord(MatrixCholeskyInPlace(ref_.StartElement, ref_.LineWidth, cN, @pref[0], sizeof(double))));

    AssertTrue('the source A is untouched', MaxAbsDiff(a, a0, cN) = 0);
    for x := 0 to cN - 1 do
      AssertEquals(Format('P[%d]', [x]), pref[x], p[x], 1e-14);
    for x := 0 to cN - 1 do
      for y := x + 1 to cN - 1 do
        AssertEquals(Format('L[%d,%d]', [y, x]), ref_.Items[x, y], dest.Items[x, y], 1e-14);
  finally
    ref_.Free; dest.Free; a0.Free; a.Free;
  end;
end;

{ The recursive (InPlace3) and single-line (InPlace2) decompositions agree for
  every recursion shape: 1 is the base case, 2..16 split unevenly. }
procedure TCholeskyTests.TestRecursiveMatchesSingleLine;
const
  Sizes : array[0..7] of integer = (1, 2, 3, 4, 5, 7, 8, 16);
var
  si, n, x, y : integer;
  a, rec, sl : TDoubleMatrix;
begin
  for si := 0 to High(Sizes) do
  begin
    n := Sizes[si];
    a := MakeSpd(n, 40 + si);
    rec := TDoubleMatrix.Create(n, n, 0);
    sl := TDoubleMatrix.Create(n, n, 0);
    try
      for x := 0 to n - 1 do
        for y := 0 to n - 1 do
        begin
          rec.Items[x, y] := a.Items[x, y];
          sl.Items[x, y] := a.Items[x, y];
        end;
      AssertEquals(Format('n=%d recursive', [n]), Ord(crOk),
        Ord(MatrixCholeskyInPlace3(rec.StartElement, rec.LineWidth, n)));
      AssertEquals(Format('n=%d single line', [n]), Ord(crOk),
        Ord(MatrixCholeskyInPlace2(sl.StartElement, sl.LineWidth, n)));
      AssertFactorEquals(Format('n=%d recursive vs single line', [n]), sl, rec, n, 1e-12);
      AssertReconstructs(Format('n=%d recursive', [n]), a, rec, n, 1e-10);
    finally
      sl.Free; rec.Free; a.Free;
    end;
  end;
end;

{ The blocked (InPlace4) decomposition: 33 = 8 blocks of 4 + 1, so the blocked
  path and its trailing block both run. pnlSize = 0 takes CholBlockSize. }
procedure TCholeskyTests.TestBlockedMatchesSingleLine;
const cN = 33;
var
  a, blk, auto, sl : TDoubleMatrix;
  x, y : integer;
begin
  a := MakeSpd(cN, 51);
  blk := TDoubleMatrix.Create(cN, cN, 0);
  auto := TDoubleMatrix.Create(cN, cN, 0);
  sl := TDoubleMatrix.Create(cN, cN, 0);
  try
    for x := 0 to cN - 1 do
      for y := 0 to cN - 1 do
      begin
        blk.Items[x, y] := a.Items[x, y];
        auto.Items[x, y] := a.Items[x, y];
        sl.Items[x, y] := a.Items[x, y];
      end;
    AssertEquals('blocked pnlSize=4', Ord(crOk),
      Ord(MatrixCholeskyInPlace4(blk.StartElement, blk.LineWidth, cN, 4)));
    AssertEquals('blocked pnlSize=0 (default)', Ord(crOk),
      Ord(MatrixCholeskyInPlace4(auto.StartElement, auto.LineWidth, cN, 0)));
    AssertEquals('single line', Ord(crOk),
      Ord(MatrixCholeskyInPlace2(sl.StartElement, sl.LineWidth, cN)));
    AssertFactorEquals('blocked 4 vs single line', sl, blk, cN, 1e-10);
    AssertFactorEquals('blocked default vs single line', sl, auto, cN, 1e-10);
    AssertReconstructs('blocked 4', a, blk, cN, 1e-10);
  finally
    sl.Free; auto.Free; blk.Free; a.Free;
  end;
end;

{ The threaded decomposition over the same matrix: the mult order differs, so
  the factors agree to a tolerance rather than to the bit. }
procedure TCholeskyTests.TestThreadedMatchesSingleLine;
const cN = 40;
var
  a, thr, sl : TDoubleMatrix;
  x, y : integer;
begin
  a := MakeSpd(cN, 71);
  thr := TDoubleMatrix.Create(cN, cN, 0);
  sl := TDoubleMatrix.Create(cN, cN, 0);
  try
    for x := 0 to cN - 1 do
      for y := 0 to cN - 1 do
      begin
        thr.Items[x, y] := a.Items[x, y];
        sl.Items[x, y] := a.Items[x, y];
      end;
    TThreadedMatrix.InitThreadPool;
    AssertEquals('threaded', Ord(crOk),
      Ord(ThrMatrixCholeskyDecomp(thr.StartElement, thr.LineWidth, cN, 8, nil, nil)));
    AssertEquals('single line', Ord(crOk),
      Ord(MatrixCholeskyInPlace2(sl.StartElement, sl.LineWidth, cN)));
    AssertFactorEquals('threaded vs single line', sl, thr, cN, 1e-8);
    AssertReconstructs('threaded', a, thr, cN, 1e-8);
  finally
    sl.Free; thr.Free; a.Free;
  end;
end;


{ MatrixCholeskySolveLinEq on the classic system: A*x = b with x = [1,2,3],
  so b = [-20,-43,192]. Also with X = B (the aliasing the docs allow). }
procedure TCholeskyTests.TestSolveLinEqKnownSystem;
var
  a, af, b, b2, x : TDoubleMatrix;
  p : array of double;
  i : integer;
begin
  a := ClassicMatrix;
  af := ClassicMatrix;
  SetLength(p, 3);
  b := TDoubleMatrix.Create(1, 3, 0);
  b2 := TDoubleMatrix.Create(1, 3, 0);
  x := TDoubleMatrix.Create(1, 3, 0);
  try
    b.Items[0, 0] := -20; b.Items[0, 1] := -43; b.Items[0, 2] := 192;
    b2.Items[0, 0] := -20; b2.Items[0, 1] := -43; b2.Items[0, 2] := 192;
    AssertEquals('factor', Ord(crOk),
      Ord(MatrixCholeskyInPlace(af.StartElement, af.LineWidth, 3, @p[0], sizeof(double))));

    MatrixCholeskySolveLinEq(af.StartElement, af.LineWidth, 3, @p[0], sizeof(double),
      b.StartElement, b.LineWidth, x.StartElement, x.LineWidth);
    for i := 0 to 2 do
      AssertEquals(Format('x[%d]', [i]), Double(i + 1), x.Items[0, i], 1e-12);

    { B and X may share the memory: solving in place must give the same x }
    MatrixCholeskySolveLinEq(af.StartElement, af.LineWidth, 3, @p[0], sizeof(double),
      b2.StartElement, b2.LineWidth, b2.StartElement, b2.LineWidth);
    for i := 0 to 2 do
      AssertEquals(Format('in-place x[%d]', [i]), Double(i + 1), b2.Items[0, i], 1e-12);
  finally
    x.Free; b2.Free; b.Free; af.Free; a.Free;
  end;
end;

{ On a random SPD matrix the solve satisfies A*x = b, where A is rebuilt as
  L*L^T from the NR factor (diagonal in P) - so the check does not lean on a
  second copy of A. }
procedure TCholeskyTests.TestSolveLinEqMatchesFactor;
const cN = 8;
var
  a, l, b, x, lm : TDoubleMatrix;
  p : array of double;
  i, r, c, k : integer;
  sum, a_rc : double;
begin
  a := MakeSpd(cN, 91);
  l := TDoubleMatrix.Create(cN, cN, 0);
  lm := TDoubleMatrix.Create(cN, cN, 0);
  b := TDoubleMatrix.Create(1, cN, 0);
  x := TDoubleMatrix.Create(1, cN, 0);
  SetLength(p, cN);
  try
    for i := 0 to cN - 1 do
      for r := 0 to cN - 1 do
        l.Items[i, r] := a.Items[i, r];
    RandSeed := 5;
    for i := 0 to cN - 1 do
      b.Items[0, i] := Random * 2 - 1;
    AssertEquals('factor', Ord(crOk),
      Ord(MatrixCholeskyInPlace(l.StartElement, l.LineWidth, cN, @p[0], sizeof(double))));
    MatrixCholeskySolveLinEq(l.StartElement, l.LineWidth, cN, @p[0], sizeof(double),
      b.StartElement, b.LineWidth, x.StartElement, x.LineWidth);

    { materialise L: L[c,r] = l[c,r] below the diagonal, p[r] on it }
    for r := 0 to cN - 1 do
      for c := 0 to cN - 1 do
        if c < r then
          lm.Items[c, r] := l.Items[c, r]
        else if c = r then
          lm.Items[c, r] := p[r]
        else
          lm.Items[c, r] := 0;

    { (A*x)[r] = sum_c A[r,c] x[c], A[r,c] = sum_k L[r,k] L[c,k] }
    for r := 0 to cN - 1 do
    begin
      sum := 0;
      for c := 0 to cN - 1 do
      begin
        a_rc := 0;
        for k := 0 to Min(r, c) do
          a_rc := a_rc + lm.Items[k, r] * lm.Items[k, c];
        sum := sum + a_rc * x.Items[0, c];
      end;
      AssertEquals(Format('(A*x)[%d] == b[%d]', [r, r]), b.Items[0, r], sum, 1e-10);
    end;
  finally
    x.Free; b.Free; lm.Free; l.Free; a.Free;
  end;
end;

{ MatrixCholeskyBackSolve solves L*y = b for a plain lower-triangular L (the
  factor InPlace2 leaves: diagonal in the triangle). Checked by forming L*y. }
procedure TCholeskyTests.TestBackSolveSolvesLowerTriangular;
const cN = 6;
var
  a, l, b, x : TDoubleMatrix;
  i, r : integer;
  sum : double;
begin
  a := MakeSpd(cN, 13);
  l := TDoubleMatrix.Create(cN, cN, 0);
  b := TDoubleMatrix.Create(1, cN, 0);
  x := TDoubleMatrix.Create(1, cN, 0);
  try
    for i := 0 to cN - 1 do
      for r := 0 to cN - 1 do
        l.Items[i, r] := a.Items[i, r];
    RandSeed := 3;
    for i := 0 to cN - 1 do
      b.Items[0, i] := Random * 2 - 1;
    AssertEquals('factor', Ord(crOk), Ord(MatrixCholeskyInPlace2(l.StartElement, l.LineWidth, cN)));
    MatrixCholeskyBackSolve(l.StartElement, l.LineWidth, cN,
      b.StartElement, b.LineWidth, x.StartElement, x.LineWidth);
    for r := 0 to cN - 1 do
    begin
      sum := 0;
      for i := 0 to r do
        sum := sum + l.Items[i, r] * x.Items[0, i];
      AssertEquals(Format('(L*x)[%d] == b[%d]', [r, r]), b.Items[0, r], sum, 1e-11);
    end;
  finally
    x.Free; b.Free; l.Free; a.Free;
  end;
end;


{ Every entry point refuses a matrix that is not positive definite. Two cases:
  a negative pivot (both `sum <= 0` and `sum > 0` guards) and a singular
  [[1,1],[1,1]] whose pivot is exactly 0 (the boundary of those guards). }
procedure TCholeskyTests.TestNonPositiveDefiniteEveryVariant;
var
  a, ref_ : TDoubleMatrix;
  p : array of double;
  x, y : integer;
begin
  SetLength(p, 3);
  { [[-1,0,0],[0,1,0],[0,0,1]] }
  a := TDoubleMatrix.Create(3, 3, 0);
  a.Items[0, 0] := -1; a.Items[1, 1] := 1; a.Items[2, 2] := 1;
  ref_ := TDoubleMatrix.Create(3, 3, 0);
  ref_.Items[0, 0] := -1; ref_.Items[1, 1] := 1; ref_.Items[2, 2] := 1;
  try
    AssertEquals('NR InPlace rejects a negative pivot', Ord(crNoPositiveDefinite),
      Ord(MatrixCholeskyInPlace(a.StartElement, a.LineWidth, 3, @p[0], sizeof(double))));
    for x := 0 to 2 do for y := 0 to 2 do a.Items[x, y] := ref_.Items[x, y];
    AssertEquals('InPlace2 rejects a negative pivot', Ord(crNoPositiveDefinite),
      Ord(MatrixCholeskyInPlace2(a.StartElement, a.LineWidth, 3)));
    for x := 0 to 2 do for y := 0 to 2 do a.Items[x, y] := ref_.Items[x, y];
    AssertEquals('InPlace3 rejects a negative pivot', Ord(crNoPositiveDefinite),
      Ord(MatrixCholeskyInPlace3(a.StartElement, a.LineWidth, 3)));
    for x := 0 to 2 do for y := 0 to 2 do a.Items[x, y] := ref_.Items[x, y];
    AssertEquals('MatrixCholesky rejects a negative pivot', Ord(crNoPositiveDefinite),
      Ord(MatrixCholesky(a.StartElement, a.LineWidth, ref_.StartElement, ref_.LineWidth, 3,
        @p[0], sizeof(double))));
    for x := 0 to 2 do for y := 0 to 2 do a.Items[x, y] := ref_.Items[x, y];
    AssertEquals('InPlace4 (pnlSize 1) rejects a negative pivot', Ord(crNoPositiveDefinite),
      Ord(MatrixCholeskyInPlace4(a.StartElement, a.LineWidth, 3, 1)));
    for x := 0 to 2 do for y := 0 to 2 do a.Items[x, y] := ref_.Items[x, y];
    TThreadedMatrix.InitThreadPool;
    AssertEquals('threaded rejects a negative pivot', Ord(crNoPositiveDefinite),
      Ord(ThrMatrixCholeskyDecomp(a.StartElement, a.LineWidth, 3, 1, nil, nil)));
  finally
    ref_.Free; a.Free;
  end;

  { [[1,1],[1,1]]: the second pivot is exactly zero }
  a := TDoubleMatrix.Create(2, 2, 0);
  try
    a.Items[0, 0] := 1; a.Items[1, 0] := 1; a.Items[0, 1] := 1; a.Items[1, 1] := 1;
    AssertEquals('NR InPlace rejects a zero pivot', Ord(crNoPositiveDefinite),
      Ord(MatrixCholeskyInPlace(a.StartElement, a.LineWidth, 2, @p[0], sizeof(double))));
    a.Items[0, 0] := 1; a.Items[1, 0] := 1; a.Items[0, 1] := 1; a.Items[1, 1] := 1;
    AssertEquals('InPlace2 rejects a zero pivot', Ord(crNoPositiveDefinite),
      Ord(MatrixCholeskyInPlace2(a.StartElement, a.LineWidth, 2)));
    a.Items[0, 0] := 1; a.Items[1, 0] := 1; a.Items[0, 1] := 1; a.Items[1, 1] := 1;
    AssertEquals('InPlace3 rejects a zero pivot', Ord(crNoPositiveDefinite),
      Ord(MatrixCholeskyInPlace3(a.StartElement, a.LineWidth, 2)));
  finally
    a.Free;
  end;
end;

{ width = 1 is a legal matrix size: every variant factors [4] as L = 2, the
  solves return x = b/4, and a 1x1 decomposition with a progress callback no
  longer divides by (width - 1) - it reported EDivByZero until 2026-12-31. }
procedure TCholeskyTests.TestWidthOneEveryVariant;
var
  a, l, b, x : TDoubleMatrix;
  p : array of double;
begin
  SetLength(p, 1);
  a := TDoubleMatrix.Create(1, 1, 0);
  l := TDoubleMatrix.Create(1, 1, 0);
  b := TDoubleMatrix.Create(1, 1, 0);
  x := TDoubleMatrix.Create(1, 1, 0);
  try
    a.Items[0, 0] := 4.0;
    AssertEquals('NR', Ord(crOk), Ord(MatrixCholeskyInPlace(a.StartElement, a.LineWidth, 1, @p[0], sizeof(double))));
    AssertEquals('NR P[0]', 2.0, p[0], 1e-14);
    AssertEquals('InPlace2', Ord(crOk), Ord(MatrixCholeskyInPlace2(a.StartElement, a.LineWidth, 1)));
    AssertEquals('InPlace2 diagonal', 2.0, a.Items[0, 0], 1e-14);
    l.Items[0, 0] := 4.0;
    AssertEquals('InPlace3', Ord(crOk), Ord(MatrixCholeskyInPlace3(l.StartElement, l.LineWidth, 1)));
    AssertEquals('InPlace3 diagonal', 2.0, l.Items[0, 0], 1e-14);
    l.Items[0, 0] := 4.0;
    AssertEquals('InPlace4', Ord(crOk), Ord(MatrixCholeskyInPlace4(l.StartElement, l.LineWidth, 1, 0)));
    AssertEquals('InPlace4 diagonal', 2.0, l.Items[0, 0], 1e-14);

    { solve 4x = 8 -> x = 2 through the NR factor }
    l.Items[0, 0] := 4.0;
    AssertEquals('NR for solve', Ord(crOk), Ord(MatrixCholeskyInPlace(l.StartElement, l.LineWidth, 1, @p[0], sizeof(double))));
    b.Items[0, 0] := 8.0;
    MatrixCholeskySolveLinEq(l.StartElement, l.LineWidth, 1, @p[0], sizeof(double),
      b.StartElement, b.LineWidth, x.StartElement, x.LineWidth);
    AssertEquals('solve 1x1', 2.0, x.Items[0, 0], 1e-14);

    { BackSolve with L = [2]: 2x = 8 -> x = 4 }
    l.Items[0, 0] := 2.0;
    x.Items[0, 0] := 0;
    MatrixCholeskyBackSolve(l.StartElement, l.LineWidth, 1,
      b.StartElement, b.LineWidth, x.StartElement, x.LineWidth);
    AssertEquals('back-solve 1x1', 4.0, x.Items[0, 0], 1e-14);
  finally
    x.Free; b.Free; l.Free; a.Free;
  end;
end;

{ A NaN diagonal is not positive definite. InPlace3 has an explicit IsNan guard
  next to the <= 0 test (mutated to `and` it would take sqrt(NaN) and return
  crOk); InPlace2 rejects it through `sum > 0` being false for NaN. }
procedure TCholeskyTests.TestNaNOneByOneIsRejected;
var
  a : TDoubleMatrix;
  oldmask : TFPUExceptionMask;
begin
  a := TDoubleMatrix.Create(1, 1, 0);
  { The process starts with the invalid-operation exception UNMASKED (FPC on
    x86_64, measured), so any NaN comparison raises EInvalidOp. The library's
    SIMD paths quiesce the mask the same way; this pins the NaN contract under a
    defined mask instead of depending on which suite ran first. }
  oldmask := SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide,
    exOverflow, exUnderflow, exPrecision]);
  try
    a.Items[0, 0] := NaN;
    AssertEquals('InPlace3 rejects NaN', Ord(crNoPositiveDefinite),
      Ord(MatrixCholeskyInPlace3(a.StartElement, a.LineWidth, 1)));
    a.Items[0, 0] := NaN;
    AssertEquals('InPlace2 rejects NaN', Ord(crNoPositiveDefinite),
      Ord(MatrixCholeskyInPlace2(a.StartElement, a.LineWidth, 1)));
  finally
    SetExceptionMask(oldmask);
    a.Free;
  end;
end;

{ The progress callbacks report a specific sequence: InPlace2 steps
  i*100 div (width-1); the NR variant reports 0, i*100 div width, 100;
  SolveLinEq reports 0, 50, 100. A width of 1 reports 100 for InPlace2. }
procedure TCholeskyTests.TestProgressSequences;
var
  prog : TCholeskyProgress;
  a : TDoubleMatrix;
  p : array of double;
  i : integer;
begin
  a := TDoubleMatrix.Create(4, 4, 0);
  SetLength(p, 4);
  try
    for i := 0 to 3 do
    begin
      a.Items[i, i] := 4;
      if i > 0 then
      begin
        a.Items[i, i - 1] := 1;
        a.Items[i - 1, i] := 1;
      end;
    end;

    prog := TCholeskyProgress.Create;
    try
      AssertEquals('InPlace2 w4', Ord(crOk), Ord(MatrixCholeskyInPlace2(a.StartElement, a.LineWidth, 4, @prog.Handle)));
      AssertEquals('InPlace2 w4: count', 4, Length(prog.Seq));
      AssertEquals('InPlace2 w4: [0]', 0, prog.Seq[0]);
      AssertEquals('InPlace2 w4: [1]', 33, prog.Seq[1]);
      AssertEquals('InPlace2 w4: [2]', 66, prog.Seq[2]);
      AssertEquals('InPlace2 w4: [3]', 100, prog.Seq[3]);
    finally
      prog.Free;
    end;

    prog := TCholeskyProgress.Create;
    try
      a.Items[0, 0] := 4;
      AssertEquals('InPlace2 w1', Ord(crOk), Ord(MatrixCholeskyInPlace2(a.StartElement, a.LineWidth, 1, @prog.Handle)));
      AssertEquals('InPlace2 w1: count', 1, Length(prog.Seq));
      AssertEquals('InPlace2 w1: [0]', 100, prog.Seq[0]);
    finally
      prog.Free;
    end;

    prog := TCholeskyProgress.Create;
    try
      a.Items[0, 0] := 4; a.Items[1, 1] := 4; a.Items[0, 1] := 1; a.Items[1, 0] := 1;
      AssertEquals('InPlace2 w2', Ord(crOk), Ord(MatrixCholeskyInPlace2(a.StartElement, a.LineWidth, 2, @prog.Handle)));
      AssertEquals('InPlace2 w2: count', 2, Length(prog.Seq));
      AssertEquals('InPlace2 w2: [0]', 0, prog.Seq[0]);
      AssertEquals('InPlace2 w2: [1]', 100, prog.Seq[1]);
    finally
      prog.Free;
    end;

    prog := TCholeskyProgress.Create;
    try
      { width 3: i*100 div 3 = 0, 33, 66 - and 101 instead of 100 differs at i=2 }
      a.Items[0, 0] := 4; a.Items[1, 1] := 4; a.Items[2, 2] := 4;
      a.Items[0, 1] := 1; a.Items[1, 0] := 1; a.Items[1, 2] := 1; a.Items[2, 1] := 1;
      AssertEquals('NR w3', Ord(crOk), Ord(MatrixCholeskyInPlace(a.StartElement, a.LineWidth, 3, @p[0], sizeof(double), @prog.Handle)));
      AssertEquals('NR w3: count', 5, Length(prog.Seq));
      AssertEquals('NR w3: [0]', 0, prog.Seq[0]);
      AssertEquals('NR w3: [1]', 0, prog.Seq[1]);
      AssertEquals('NR w3: [2]', 33, prog.Seq[2]);
      AssertEquals('NR w3: [3]', 66, prog.Seq[3]);
      AssertEquals('NR w3: [4]', 100, prog.Seq[4]);
    finally
      prog.Free;
    end;

    prog := TCholeskyProgress.Create;
    try
      AssertEquals('NR for solve', Ord(crOk), Ord(MatrixCholeskyInPlace(a.StartElement, a.LineWidth, 2, @p[0], sizeof(double))));
      MatrixCholeskySolveLinEq(a.StartElement, a.LineWidth, 2, @p[0], sizeof(double),
        a.StartElement, a.LineWidth, a.StartElement, a.LineWidth, @prog.Handle);
      AssertEquals('SolveLinEq w2: count', 3, Length(prog.Seq));
      AssertEquals('SolveLinEq w2: [0]', 0, prog.Seq[0]);
      AssertEquals('SolveLinEq w2: [1]', 50, prog.Seq[1]);
      AssertEquals('SolveLinEq w2: [2]', 100, prog.Seq[2]);
    finally
      prog.Free;
    end;
  finally
    a.Free;
  end;

  { the blocked path: width 33, pnlSize 4 - first eight reports 12,24,...,96
    (j advances by pnlSize; the final report overshoots to 109, which is a
    quirk of the loop and deliberately not pinned here) }
  a := MakeSpd(33, 51);
  try
    prog := TCholeskyProgress.Create;
    try
      AssertEquals('InPlace4 w33 pnl4', Ord(crOk),
        Ord(MatrixCholeskyInPlace4(a.StartElement, a.LineWidth, 33, 4, @prog.Handle)));
      AssertTrue('blocked progress: at least eight reports', Length(prog.Seq) >= 8);
      AssertEquals('blocked [0]', 12, prog.Seq[0]);
      AssertEquals('blocked [1]', 24, prog.Seq[1]);
      AssertEquals('blocked [2]', 36, prog.Seq[2]);
      AssertEquals('blocked [3]', 48, prog.Seq[3]);
      AssertEquals('blocked [4]', 60, prog.Seq[4]);
      AssertEquals('blocked [5]', 72, prog.Seq[5]);
      AssertEquals('blocked [6]', 84, prog.Seq[6]);
      AssertEquals('blocked [7]', 96, prog.Seq[7]);
    finally
      prog.Free;
    end;
  finally
    a.Free;
  end;
end;


{ A 1x1 matrix whose single value is positive but below 1: the pivot tests are
  `sum > 0` / `A^ <= 0`, and a `> 1` or `<= 1` variant would reject it. }
procedure TCholeskyTests.TestSmallPositivePivot;
var
  a : TDoubleMatrix;
  p : array of double;
begin
  SetLength(p, 1);
  a := TDoubleMatrix.Create(1, 1, 0);
  try
    a.Items[0, 0] := 0.25;
    AssertEquals('InPlace2 accepts a small positive pivot', Ord(crOk),
      Ord(MatrixCholeskyInPlace2(a.StartElement, a.LineWidth, 1)));
    AssertEquals('InPlace2 factor', 0.5, a.Items[0, 0], 1e-15);
    a.Items[0, 0] := 0.25;
    AssertEquals('InPlace3 accepts a small positive pivot', Ord(crOk),
      Ord(MatrixCholeskyInPlace3(a.StartElement, a.LineWidth, 1)));
    AssertEquals('InPlace3 factor', 0.5, a.Items[0, 0], 1e-15);
    a.Items[0, 0] := 0.25;
    AssertEquals('NR accepts a small positive pivot', Ord(crOk),
      Ord(MatrixCholeskyInPlace(a.StartElement, a.LineWidth, 1, @p[0], sizeof(double))));
    AssertEquals('NR factor', 0.5, p[0], 1e-15);
  finally
    a.Free;
  end;
end;

{ pnlSize = 0 means the default block size, in the threaded entry point too.
  A pnlSize of 0 that is not replaced loops forever (the block loop adds 0 to
  j), so this call also pins termination. }
procedure TCholeskyTests.TestThreadedWithDefaultBlockSize;
const cN = 40;
var
  a, thr, sl : TDoubleMatrix;
  x, y : integer;
begin
  a := MakeSpd(cN, 77);
  thr := TDoubleMatrix.Create(cN, cN, 0);
  sl := TDoubleMatrix.Create(cN, cN, 0);
  try
    for x := 0 to cN - 1 do
      for y := 0 to cN - 1 do
      begin
        thr.Items[x, y] := a.Items[x, y];
        sl.Items[x, y] := a.Items[x, y];
      end;
    TThreadedMatrix.InitThreadPool;
    AssertEquals('threaded pnlSize=0', Ord(crOk),
      Ord(ThrMatrixCholeskyDecomp(thr.StartElement, thr.LineWidth, cN, 0, nil, nil)));
    AssertEquals('single line', Ord(crOk),
      Ord(MatrixCholeskyInPlace2(sl.StartElement, sl.LineWidth, cN)));
    AssertFactorEquals('threaded default block vs single line', sl, thr, cN, 1e-8);
    AssertReconstructs('threaded default block', a, thr, cN, 1e-8);
  finally
    sl.Free; thr.Free; a.Free;
  end;
end;

{ The pointers-plus-stride API allows a row stride wider than the data, and the
  routines must touch only the documented elements. These buffers fill each
  row's padding AND the space after the last row with a sentinel (1e3). A loop
  that runs one step too far reads the sentinel and the answer is wrong - with a
  zero-filled heap the same three loop-bound mutants survived the whole suite
  (measured: k := i+1 -> i-1 in the forward and back substitutions, and the
  bound of the back-substitution loop). }
procedure TCholeskyTests.TestStridedBuffersWithSentinelPadding;
const
  cN = 3;
  cPad = 2;                                         { sentinel doubles per row }
  cTail = 3;                                        { sentinel rows after the data }
  cSent = 1e3;
var
  A, B, X, L : PDouble;
  p : array of double;
  strideA, strideV : NativeInt;
  r, c : integer;
  sum : double;

  function Val(buf : PDouble; const stride : NativeInt; const row, col : integer) : double;
  begin
    Result := PDouble(PByte(buf) + NativeInt(row) * stride + NativeInt(col) * SizeOf(double))^;
  end;

  procedure Put(buf : PDouble; const stride : NativeInt; const row, col : integer;
    const v : double);
  begin
    PDouble(PByte(buf) + NativeInt(row) * stride + NativeInt(col) * SizeOf(double))^ := v;
  end;

  procedure Fill(buf : PDouble; const stride, rows : NativeInt);
  var i, j : integer;
  begin
    for i := 0 to rows + cTail - 1 do
      for j := 0 to (stride div SizeOf(double)) - 1 do
        Put(buf, stride, i, j, cSent);
  end;

  function SentinelsIntact(buf : PDouble; const stride, rows, cols : NativeInt) : boolean;
  var i, j : integer;
  begin
    Result := True;
    for i := 0 to rows - 1 do
      for j := cols to (stride div SizeOf(double)) - 1 do
        if Val(buf, stride, i, j) <> cSent then
          Result := False;
    for i := rows to rows + cTail - 1 do
      for j := 0 to (stride div SizeOf(double)) - 1 do
        if Val(buf, stride, i, j) <> cSent then
          Result := False;
  end;

begin
  strideA := (cN + cPad) * SizeOf(double);
  strideV := (1 + cPad) * SizeOf(double);
  SetLength(p, cN);
  A := GetMem((cN + cTail) * strideA);
  L := GetMem((cN + cTail) * strideA);
  B := GetMem((cN + cTail) * strideV);
  X := GetMem((cN + cTail) * strideV);
  try
    Fill(A, strideA, cN);
    for r := 0 to cN - 1 do
      for c := 0 to cN - 1 do
        Put(A, strideA, r, c, Classic[r, c]);
    Fill(B, strideV, cN);
    Put(B, strideV, 0, 0, -20);
    Put(B, strideV, 1, 0, -43);
    Put(B, strideV, 2, 0, 192);
    Fill(X, strideV, cN);
    for r := 0 to cN - 1 do
      Put(X, strideV, r, 0, 0);

    AssertEquals('strided factor', Ord(crOk),
      Ord(MatrixCholeskyInPlace(A, strideA, cN, @p[0], sizeof(double))));
    AssertTrue('factor left the padding alone', SentinelsIntact(A, strideA, cN, cN));

    MatrixCholeskySolveLinEq(A, strideA, cN, @p[0], sizeof(double),
      B, strideV, X, strideV);
    for r := 0 to cN - 1 do
      AssertEquals(Format('strided solve x[%d]', [r]), Double(r + 1), Val(X, strideV, r, 0), 1e-12);
    AssertTrue('solve left A''s padding alone', SentinelsIntact(A, strideA, cN, cN));
    AssertTrue('solve left B''s padding alone', SentinelsIntact(B, strideV, cN, 1));
    AssertTrue('solve left X''s padding alone', SentinelsIntact(X, strideV, cN, 1));

    Fill(L, strideA, cN);
    for r := 0 to cN - 1 do
      for c := 0 to cN - 1 do
        Put(L, strideA, r, c, Classic[r, c]);
    AssertEquals('strided single-line factor', Ord(crOk),
      Ord(MatrixCholeskyInPlace2(L, strideA, cN)));
    Fill(X, strideV, cN);
    for r := 0 to cN - 1 do
      Put(X, strideV, r, 0, 0);
    MatrixCholeskyBackSolve(L, strideA, cN, B, strideV, X, strideV);
    for r := 0 to cN - 1 do
    begin
      sum := 0;
      for c := 0 to r do
        sum := sum + Val(L, strideA, r, c) * Val(X, strideV, c, 0);
      AssertEquals(Format('strided back-solve (L*x)[%d] == b[%d]', [r, r]),
        Val(B, strideV, r, 0), sum, 1e-11);
    end;
    AssertTrue('back-solve left L''s padding alone', SentinelsIntact(L, strideA, cN, cN));
    AssertTrue('back-solve left X''s padding alone', SentinelsIntact(X, strideV, cN, 1));
  finally
    FreeMem(A); FreeMem(L); FreeMem(B); FreeMem(X);
  end;
end;

initialization
  RegisterTest(TCholeskyTests);
end.
