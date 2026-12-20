// ###########################################################
// #### vmath - double-precision matrix and numerical library
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###########################################################
// FPCUnit tests for the double-precision element-wise transcendentals:
// exp/log/sin/cos/atan kernels and the composed functions, across every
// instruction tier supported by the CPU, with odd widths, padded line widths,
// special values, large sin/cos arguments (libm fallback) and atan2.
unit TestTranscendental;

{$MODE OBJFPC}{$H+}

interface

uses
  SysUtils, Math, fpcunit, testregistry, MatrixConst, MatrixASMStubSwitch,
  CPUFeatures;

type
  TUnaryMatrixProc = procedure(Dest : PDouble; const LineWidth, Width, Height : NativeInt);
  TDoubleValues = array of double;

  TTranscendentalTests = class(TTestCase)
  private
    function CompareValue(const name : string; tier : TCPUInstrType;
      got, expected : double; relTol, absTol : double) : boolean;
    procedure CheckUnary(const name : string; op : byte; proc : TUnaryMatrixProc;
                         lo, hi : double; relTol, absTol : double);
    procedure CheckValues(const name : string; op : byte; proc : TUnaryMatrixProc;
                          const values : array of double; relTol, absTol : double);
    procedure CheckUnaryAllTiers(const name : string; op : byte; proc : TUnaryMatrixProc;
                                 const values : array of double; relTol, absTol : double);
  published
    procedure TestExpLogAcrossTiers;
    procedure TestTrigAcrossTiers;
    procedure TestInverseTrigAcrossTiers;
    procedure TestHyperbolicAndPowerAcrossTiers;
    procedure TestSpecialValues;
    procedure TestSinCosPairAndLargeArguments;
    procedure TestAtan2SpecialAndAcrossTiers;
    procedure TestWidthTailAndPadding;
    procedure TestOutOfPlaceVariants;
  end;

implementation

const
  QuietFPUMask = [exInvalidOp, exDenormalized, exZeroDivide, exOverflow,
    exUnderflow, exPrecision];
  W = 53;
  H = 3;
  Stride = 57;   // padded line width (4 poison doubles per row)

type
  TBuffer = record
    Base : Pointer;
    Data : PDouble;
  end;

function IsNaNBit(const v : double) : boolean;
var
  Bits : QWord;
begin
  Bits := PQWord(@v)^ and QWord($7FFFFFFFFFFFFFFF);
  Result := Bits > QWord($7FF0000000000000);
end;

function SignBitSet(const v : double) : boolean;
begin
  Result := (PQWord(@v)^ and QWord($8000000000000000)) <> 0;
end;

function TierLabel(t : TCPUInstrType) : string;
begin
  case t of
    itFPU : Result := 'FPU';
    itSSE : Result := 'SSE';
    itAVX : Result := 'AVX';
    itFMA : Result := 'FMA';
    itAVX512 : Result := 'AVX512';
  else
    Result := '?';
  end;
end;

function TierAvailable(t : TCPUInstrType) : boolean;
begin
  case t of
    itFPU : Result := True;
    itSSE : Result := IsSSE3Present;
    itAVX : Result := IsAVXPresent;
    itFMA : Result := IsFMAPresent;
    itAVX512 : Result := IsAVX512FullPresent;
  else
    Result := False;
  end;
end;

procedure SetTier(t : TCPUInstrType);
begin
  InitMathFunctions(t, False);
end;

function NewBuffer : TBuffer;
var
  y : integer;
  p : PDouble;
begin
  Result.Base := GetMem(H * Stride * SizeOf(double) + 128);
  if Result.Base = nil then
    raise Exception.Create('out of memory');
  Result.Data := PDouble((NativeUInt(Result.Base) + 63) and not NativeUInt(63));
  FillChar(Result.Data^, H * Stride * SizeOf(double), 0);
  for y := 0 to H - 1 do
  begin
    p := PDouble(PByte(Result.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
    p[W] := 12345.0;
    p[W + 1] := -777.5;
    p[W + 2] := 42.25;
    p[W + 3] := 0.125;
  end;
end;

procedure FreeBuffer(var b : TBuffer);
begin
  if b.Base <> nil then
    FreeMem(b.Base);
  b.Base := nil;
  b.Data := nil;
end;

function RefOp(op : byte; const v : double) : double;
var
  av, t : double;
begin
  if IsNaNBit(v) then
    exit(NaN);
  case op of
    1 : Result := Abs(v);
    2 : if IsInfinite(v) then Result := NaN else Result := Sin(v);
    3 : if IsInfinite(v) then Result := NaN else Result := Cos(v);
    4 : begin
          if v >= 709.782712893384 then Result := Infinity
          else if v <= -745.1332191019412 then Result := 0.0
          else Result := Exp(v);
        end;
    5 : begin
          if v > 0 then
          begin
            if IsInfinite(v) then Result := Infinity
            else Result := Ln(v);
          end
          else if v = 0 then Result := NegInfinity
          else Result := NaN;
        end;
    6 : begin
          av := Abs(v);
          if av > 20.0 then t := 1.0
          else t := 1.0 - 2.0 / (Exp(2.0 * av) + 1.0);
          if v < 0 then t := -t;
          Result := t;
        end;
    7 : Result := ArcTan(v);
    8 : begin
          if v * Ln(2.0) >= 709.782712893384 then Result := Infinity
          else if v * Ln(2.0) <= -745.1332191019412 then Result := 0.0
          else Result := Exp(v * Ln(2.0));
        end;
    9 : begin
          if v >= 709.782712893384 then Result := Infinity
          else if v <= -745.1332191019412 then Result := -1.0
          else Result := ExpM1(v);
        end;
    10 : begin
           if IsInfinite(v) then
           begin
             if v > 0 then Result := Infinity else Result := NaN;
           end
           else if v = -1.0 then Result := NegInfinity
           else if v < -1.0 then Result := NaN
           else Result := LnXP1(v);
         end;
    11 : begin
           if IsInfinite(v) then Result := NaN
           else Result := Sin(v) / Cos(v);
         end;
    12 : begin
           if (v < -1.0) or (v > 1.0) then Result := NaN
           else if v = 1.0 then Result := Pi / 2.0
           else if v = -1.0 then Result := -Pi / 2.0
           else Result := ArcSin(v);
         end;
    13 : begin
           if (v < -1.0) or (v > 1.0) then Result := NaN
           else if v = 1.0 then Result := 0.0
           else if v = -1.0 then Result := Pi
           else Result := ArcCos(v);
         end;
    14 : begin
           if v > 709.78 then Result := Infinity
           else if v < -709.78 then Result := -Infinity
           else Result := Sinh(v);
         end;
    15 : begin
           av := Abs(v);
           if av > 709.78 then Result := Infinity
           else Result := Cosh(v);
         end;
    16 : begin
           if IsInfinite(v) then Result := v
           else Result := ArcSinH(v);
         end;
    17 : begin
           if v < 1.0 then Result := NaN
           else if v = 1.0 then Result := 0.0
           else if IsInfinite(v) then Result := Infinity
           else Result := ArcCosH(v);
         end;
    18 : begin
           if (v < -1.0) or (v > 1.0) then Result := NaN
           else if v = 1.0 then Result := Infinity
           else if v = -1.0 then Result := NegInfinity
           else Result := ArcTanH(v);
         end;
    19 : begin
           if v = 0.0 then Result := v
           else if IsInfinite(v) then Result := v
           else if v < 0.0 then Result := -Exp(Ln(-v) / 3.0)
           else Result := Exp(Ln(v) / 3.0);
         end;
    20 : begin
           if v > 0 then
           begin
             if IsInfinite(v) then Result := Infinity
             else Result := Ln(v) / Ln(2.0);
           end
           else if v = 0 then Result := NegInfinity
           else Result := NaN;
         end;
    21 : begin
           if v > 0 then
           begin
             if IsInfinite(v) then Result := Infinity
             else Result := Ln(v) / Ln(10.0);
           end
           else if v = 0 then Result := NegInfinity
           else Result := NaN;
         end;
  else
    Result := NaN;
  end;
end;

function TTranscendentalTests.CompareValue(const name : string; tier : TCPUInstrType;
  got, expected : double; relTol, absTol : double) : boolean;
var
  e : double;
begin
  Result := True;
  if IsNaNBit(expected) then
  begin
    if not IsNaNBit(got) then
    begin
      Fail(Format('%s [%s]: expected NaN, got %.17g', [name, TierLabel(tier), got]));
      Result := False;
    end;
    exit;
  end;
  if IsInfinite(expected) then
  begin
    if got <> expected then
    begin
      Fail(Format('%s [%s]: expected %g, got %.17g', [name, TierLabel(tier), expected, got]));
      Result := False;
    end;
    exit;
  end;
  if IsNaNBit(got) or IsInfinite(got) then
  begin
    Fail(Format('%s [%s]: expected %.17g, got %.17g', [name, TierLabel(tier), expected, got]));
    Result := False;
    exit;
  end;
  e := Abs(got - expected);
  if Abs(expected) > 1e-300 then
    e := Min(e / Abs(expected), e + 1e-300);
  if e > Max(relTol, absTol) then
  begin
    Fail(Format('%s [%s]: got %.17g expected %.17g (err %.3e)',
                [name, TierLabel(tier), got, expected, e]));
    Result := False;
  end;
end;

procedure TTranscendentalTests.CheckValues(const name : string; op : byte;
  proc : TUnaryMatrixProc; const values : array of double;
  relTol, absTol : double);
var
  b : TBuffer;
  t : TCPUInstrType;
  i, n : integer;
  p : PDouble;
  expv, got : double;
begin
  for t := itFPU to itAVX512 do
  begin
    if not TierAvailable(t) then Continue;
    SetTier(t);
    if GetCurCPUInstrType <> t then Continue;
    b := NewBuffer;
    try
      n := Length(values);
      for i := 0 to n - 1 do
      begin
        p := PDouble(PByte(b.Data) + NativeUInt(i div W) * NativeUInt(Stride * SizeOf(double)));
        p[i mod W] := values[i];
      end;
      proc(b.Data, Stride * SizeOf(double), W, H);
      for i := 0 to n - 1 do
      begin
        p := PDouble(PByte(b.Data) + NativeUInt(i div W) * NativeUInt(Stride * SizeOf(double)));
        got := p[i mod W];
        expv := RefOp(op, values[i]);
        if not CompareValue(name, t, got, expv, relTol, absTol) then
          exit;
      end;
    finally
      FreeBuffer(b);
    end;
  end;
end;

procedure TTranscendentalTests.CheckUnaryAllTiers(const name : string; op : byte;
  proc : TUnaryMatrixProc; const values : array of double;
  relTol, absTol : double);
begin
  CheckValues(name, op, proc, values, relTol, absTol);
end;

procedure TTranscendentalTests.CheckUnary(const name : string; op : byte;
  proc : TUnaryMatrixProc; lo, hi : double; relTol, absTol : double);
var
  b : TBuffer;
  t : TCPUInstrType;
  x, y : integer;
  p : PDouble;
  v, expv, got : double;
begin
  for t := itFPU to itAVX512 do
  begin
    if not TierAvailable(t) then Continue;
    SetTier(t);
    if GetCurCPUInstrType <> t then Continue;
    b := NewBuffer;
    try
      for y := 0 to H - 1 do
      begin
        p := PDouble(PByte(b.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        for x := 0 to W - 1 do
        begin
          v := lo + (hi - lo) * (y * W + x + 0.5) / (W * H);
          p[x] := v;
        end;
      end;
      proc(b.Data, Stride * SizeOf(double), W, H);
      for y := 0 to H - 1 do
      begin
        p := PDouble(PByte(b.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        for x := 0 to W - 1 do
        begin
          v := lo + (hi - lo) * (y * W + x + 0.5) / (W * H);
          expv := RefOp(op, v);
          got := p[x];
          if not CompareValue(name, t, got, expv, relTol, absTol) then
            exit;
        end;
      end;
    finally
      FreeBuffer(b);
    end;
  end;
end;

procedure TTranscendentalTests.TestExpLogAcrossTiers;
begin
  SetExceptionMask(QuietFPUMask);
  CheckUnary('exp', 4, @MatrixExp, -20.0, 20.0, 1e-12, 1e-12);
  CheckUnary('ln', 5, @MatrixLn, 0.001, 100.0, 1e-12, 1e-12);
  CheckUnary('log alias', 5, @MatrixLog, 0.001, 100.0, 1e-12, 1e-12);
  CheckUnary('log2', 20, @MatrixLog2, 0.001, 100.0, 1e-12, 1e-12);
  CheckUnary('log10', 21, @MatrixLog10, 0.001, 100.0, 1e-12, 1e-12);
  CheckUnary('exp2', 8, @MatrixExp2, -10.0, 10.0, 1e-12, 1e-12);
  CheckUnary('expm1', 9, @MatrixExpm1, -5.0, 5.0, 1e-12, 1e-12);
  CheckUnary('log1p', 10, @MatrixLog1p, -0.5, 5.0, 1e-12, 1e-12);
  CheckUnary('tanh', 6, @MatrixTanh, -5.0, 5.0, 1e-12, 1e-12);
end;

procedure TTranscendentalTests.TestTrigAcrossTiers;
begin
  SetExceptionMask(QuietFPUMask);
  CheckUnary('sin', 2, @MatrixSin, -10.0, 10.0, 1e-12, 1e-12);
  CheckUnary('cos', 3, @MatrixCos, -10.0, 10.0, 1e-12, 1e-12);
  CheckUnary('tan', 11, @MatrixTan, -1.4, 1.4, 1e-12, 1e-12);
end;

procedure TTranscendentalTests.TestInverseTrigAcrossTiers;
begin
  SetExceptionMask(QuietFPUMask);
  CheckUnary('atan', 7, @MatrixAtan, -20.0, 20.0, 1e-12, 1e-12);
  CheckUnary('asin', 12, @MatrixAsin, -0.999, 0.999, 1e-12, 1e-12);
  CheckUnary('acos', 13, @MatrixAcos, -0.999, 0.999, 1e-12, 1e-12);
end;

procedure TTranscendentalTests.TestHyperbolicAndPowerAcrossTiers;
begin
  SetExceptionMask(QuietFPUMask);
  CheckUnary('sinh', 14, @MatrixSinh, -5.0, 5.0, 1e-12, 1e-12);
  CheckUnary('cosh', 15, @MatrixCosh, -5.0, 5.0, 1e-12, 1e-12);
  CheckUnary('asinh', 16, @MatrixAsinh, -5.0, 5.0, 1e-12, 1e-12);
  CheckUnary('acosh', 17, @MatrixAcosh, 1.001, 5.0, 1e-12, 1e-12);
  CheckUnary('atanh', 18, @MatrixAtanh, -0.999, 0.999, 1e-12, 1e-12);
  CheckUnary('cbrt', 19, @MatrixCbrt, -8.0, 8.0, 1e-12, 1e-12);
end;

procedure TTranscendentalTests.TestSpecialValues;
var
  v : array[0..10] of double;
begin
  SetExceptionMask(QuietFPUMask);
  v[0] := -Infinity; v[1] := -10.0; v[2] := -1.0; v[3] := -0.0; v[4] := 0.0;
  v[5] := 1.0; v[6] := 10.0; v[7] := 700.0; v[8] := 800.0; v[9] := Infinity;
  v[10] := NaN;

  CheckUnaryAllTiers('exp special', 4, @MatrixExp, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('ln special', 5, @MatrixLn, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('sin special', 2, @MatrixSin, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('cos special', 3, @MatrixCos, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('atan special', 7, @MatrixAtan, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('tanh special', 6, @MatrixTanh, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('sinh special', 14, @MatrixSinh, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('cosh special', 15, @MatrixCosh, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('asinh special', 16, @MatrixAsinh, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('acosh special', 17, @MatrixAcosh, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('atanh special', 18, @MatrixAtanh, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('cbrt special', 19, @MatrixCbrt, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('asin special', 12, @MatrixAsin, v, 1e-12, 1e-12);
  CheckUnaryAllTiers('acos special', 13, @MatrixAcos, v, 1e-12, 1e-12);
end;

procedure TTranscendentalTests.TestSinCosPairAndLargeArguments;
const
  sin1e30 = 9.3314689311758247E-003;
  cos1e30 = -9.9995646089596646E-001;
var
  bs, bc : TBuffer;
  t : TCPUInstrType;
  x, y : integer;
  ps, pc : PDouble;
  v, got, expv : double;
begin
  SetExceptionMask(QuietFPUMask);
  for t := itFPU to itAVX512 do
  begin
    if not TierAvailable(t) then Continue;
    SetTier(t);
    if GetCurCPUInstrType <> t then Continue;

    bs := NewBuffer;
    bc := NewBuffer;
    try
      for y := 0 to H - 1 do
      begin
        ps := PDouble(PByte(bs.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        pc := PDouble(PByte(bc.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        for x := 0 to W - 1 do
        begin
          v := -5.0 + (y * W + x) * 0.17;
          if (y = 0) and (x = 0) then v := 0.0
          else if (y = 0) and (x = 1) then v := -0.0
          else if (y = 0) and (x = 2) then v := 1e30
          else if (y = 0) and (x = 3) then v := -1e30
          else if (y = 0) and (x = 4) then v := Infinity
          else if (y = 0) and (x = 5) then v := NaN;
          ps[x] := v;
          pc[x] := v;
        end;
      end;
      MatrixSinCos(bs.Data, bc.Data, Stride * SizeOf(double), W, H);
      for y := 0 to H - 1 do
      begin
        ps := PDouble(PByte(bs.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        pc := PDouble(PByte(bc.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        for x := 0 to W - 1 do
        begin
          v := -5.0 + (y * W + x) * 0.17;
          if (y = 0) and (x = 0) then
          begin
            if ps[x] <> 0.0 then Fail('sin(0) != 0');
            if pc[x] <> 1.0 then Fail('cos(0) != 1');
          end
          else if (y = 0) and (x = 1) then
          begin
            if not SignBitSet(ps[x]) then Fail('sin(-0) lost sign');
            if pc[x] <> 1.0 then Fail('cos(-0) != 1');
          end
          else if (y = 0) and (x = 2) then
          begin
            if not CompareValue('sin 1e30', t, ps[x], sin1e30, 1e-12, 1e-12) then exit;
            if not CompareValue('cos 1e30', t, pc[x], cos1e30, 1e-12, 1e-12) then exit;
          end
          else if (y = 0) and (x = 3) then
          begin
            if not CompareValue('sin -1e30', t, ps[x], -sin1e30, 1e-12, 1e-12) then exit;
            if not CompareValue('cos -1e30', t, pc[x], cos1e30, 1e-12, 1e-12) then exit;
          end
          else if (y = 0) and (x = 4) then
          begin
            if not IsNaNBit(ps[x]) then Fail('sin(Inf) must be NaN');
            if not IsNaNBit(pc[x]) then Fail('cos(Inf) must be NaN');
          end
          else if (y = 0) and (x = 5) then
          begin
            if not IsNaNBit(ps[x]) then Fail('sin(NaN) must be NaN');
            if not IsNaNBit(pc[x]) then Fail('cos(NaN) must be NaN');
          end
          else
          begin
            if not CompareValue('sin', t, ps[x], RefOp(2, v), 1e-12, 1e-12) then exit;
            if not CompareValue('cos', t, pc[x], RefOp(3, v), 1e-12, 1e-12) then exit;
          end;
        end;
      end;
    finally
      FreeBuffer(bc);
      FreeBuffer(bs);
    end;
  end;
end;

procedure TTranscendentalTests.TestAtan2SpecialAndAcrossTiers;
var
  b, bx, by : TBuffer;
  t : TCPUInstrType;
  x, y : integer;
  pd, py, px : PDouble;
  vy, vx, expv, got : double;
begin
  SetExceptionMask(QuietFPUMask);
  for t := itFPU to itAVX512 do
  begin
    if not TierAvailable(t) then Continue;
    SetTier(t);
    if GetCurCPUInstrType <> t then Continue;
    b := NewBuffer;
    bx := NewBuffer;
    by := NewBuffer;
    try
      for y := 0 to H - 1 do
      begin
        pd := PDouble(PByte(b.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        px := PDouble(PByte(bx.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        py := PDouble(PByte(by.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        for x := 0 to W - 1 do
        begin
          vy := -6.0 + (((y * W + x) mod 13) - 6) * 0.7;
          vx := -4.0 + (((y * W + x) mod 11) - 5) * 0.6;
          if (y = 0) and (x < 14) then
          begin
            case x of
              0 : begin vx := 0.0; vy := 0.0; end;
              1 : begin vx := -0.0; vy := 0.0; end;
              2 : begin vx := 0.0; vy := -0.0; end;
              3 : begin vx := -0.0; vy := -0.0; end;
              4 : begin vx := Infinity; vy := Infinity; end;
              5 : begin vx := -Infinity; vy := Infinity; end;
              6 : begin vx := Infinity; vy := -Infinity; end;
              7 : begin vx := -Infinity; vy := -Infinity; end;
              8 : begin vx := 0.0; vy := 3.0; end;
              9 : begin vx := 0.0; vy := -3.0; end;
              10 : begin vx := -3.0; vy := 0.0; end;
              11 : begin vx := -3.0; vy := -0.0; end;
              12 : begin vx := NaN; vy := 1.0; end;
              13 : begin vx := 1.0; vy := NaN; end;
            end;
          end;
          px[x] := vx;
          py[x] := vy;
        end;
      end;
      MatrixAtan2(b.Data, Stride * SizeOf(double), by.Data, Stride * SizeOf(double),
                  bx.Data, Stride * SizeOf(double), W, H);
      for y := 0 to H - 1 do
      begin
        pd := PDouble(PByte(b.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        px := PDouble(PByte(bx.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        py := PDouble(PByte(by.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        for x := 0 to W - 1 do
        begin
          vy := py[x];
          vx := px[x];
          got := pd[x];
          if IsNaNBit(vx) or IsNaNBit(vy) then
            expv := NaN
          else
            expv := ArcTan2(vy, vx);
          if not CompareValue('atan2', t, got, expv, 1e-12, 1e-12) then
            exit;
        end;
      end;
    finally
      FreeBuffer(b);
      FreeBuffer(bx);
      FreeBuffer(by);
    end;
  end;
end;

type
  TToMatrixProc = procedure(Dest : PDouble; const DestLineWidth : NativeInt;
    Src : PDouble; const SrcLineWidth : NativeInt; Width, Height : NativeInt);

function ToProcForOp(op : byte) : TToMatrixProc;
begin
  case op of
    2 : Result := @MatrixSinTo;
    3 : Result := @MatrixCosTo;
    4 : Result := @MatrixExpTo;
    5 : Result := @MatrixLnTo;
    6 : Result := @MatrixLogTo;
    7 : Result := @MatrixAtanTo;
    9 : Result := @MatrixExpm1To;
    10 : Result := @MatrixLog1pTo;
    11 : Result := @MatrixTanTo;
    14 : Result := @MatrixSinhTo;
    15 : Result := @MatrixCoshTo;
    16 : Result := @MatrixAsinhTo;
    17 : Result := @MatrixAcoshTo;
    18 : Result := @MatrixAtanhTo;
    20 : Result := @MatrixLog2To;
    21 : Result := @MatrixLog10To;
  else
    Result := nil;
  end;
end;

function ToInput(op : byte; u : double) : double;
begin
  case op of
    4 : Result := -20.0 + u * 40.0;
    5, 6, 20, 21 : Result := 0.02 + u * 20.0;
    9 : Result := -5.0 + u * 10.0;
    10 : Result := -0.95 + u * 10.0;
    11 : Result := -3.0 + u * 6.0;
    14, 15, 16 : Result := -8.0 + u * 16.0;
    17 : Result := 1.005 + u * 8.0;
    18 : Result := -0.95 + u * 1.9;
    7 : Result := -20.0 + u * 40.0;
  else
    Result := -5.0 + u * 10.0;
  end;
end;

procedure TTranscendentalTests.TestOutOfPlaceVariants;
const
  cOps : array[0..15] of byte = (2, 3, 4, 5, 6, 7, 9, 10, 11, 14, 15, 16,
    17, 18, 20, 21);
  cSrcStride = 61;
  cDstStride = 57;
  cPoison = 12345.0;
var
  srcBase, dstBase : Pointer;
  src, dst, aliasBuf : PDouble;
  t : TCPUInstrType;
  oi, y, x, op, rOp : integer;
  proc : TToMatrixProc;
  v, expected, got : double;
  sd, dd, ad : PDouble;
begin
  SetExceptionMask(QuietFPUMask);
  for t := itFPU to itAVX512 do
  begin
    if not TierAvailable(t) then Continue;
    SetTier(t);
    if GetCurCPUInstrType <> t then Continue;
    for oi := 0 to High(cOps) do
    begin
      op := cOps[oi];
      proc := ToProcForOp(op);
      if proc = nil then Continue;
      rOp := op;
      if rOp = 6 then rOp := 5;

      srcBase := GetMem(H * cSrcStride * SizeOf(double) + 128);
      dstBase := GetMem(H * cDstStride * SizeOf(double) + 128);
      if (srcBase = nil) or (dstBase = nil) then
        raise Exception.Create('out of memory');
      src := PDouble((NativeUInt(srcBase) + 63) and not NativeUInt(63));
      dst := PDouble((NativeUInt(dstBase) + 63) and not NativeUInt(63));
      try
        FillChar(src^, H * cSrcStride * SizeOf(double), 0);
        FillChar(dst^, H * cDstStride * SizeOf(double), 0);
        for y := 0 to H - 1 do
        begin
          sd := PDouble(PByte(src) + NativeUInt(y) * NativeUInt(cSrcStride * SizeOf(double)));
          dd := PDouble(PByte(dst) + NativeUInt(y) * NativeUInt(cDstStride * SizeOf(double)));
          for x := 0 to cSrcStride - 1 do sd[x] := cPoison;
          for x := 0 to cDstStride - 1 do dd[x] := cPoison;
          for x := 0 to W - 1 do
            sd[x] := ToInput(op, ((y * W) + x + 0.5) / (W * H));
        end;

        proc(dst, cDstStride * SizeOf(double), src, cSrcStride * SizeOf(double), W, H);

        for y := 0 to H - 1 do
        begin
          sd := PDouble(PByte(src) + NativeUInt(y) * NativeUInt(cSrcStride * SizeOf(double)));
          dd := PDouble(PByte(dst) + NativeUInt(y) * NativeUInt(cDstStride * SizeOf(double)));
          for x := 0 to W - 1 do
          begin
            v := sd[x];
            expected := RefOp(rOp, v);
            got := dd[x];
            if not CompareValue('to op ' + IntToStr(op), t, got, expected, 1e-12, 1e-12) then
              exit;
          end;
          for x := W to cDstStride - 1 do
            if dd[x] <> cPoison then
            begin
              Fail(Format('to op %d [%s]: dst padding at %d changed to %.17g',
                [op, TierLabel(t), x, dd[x]]));
              exit;
            end;
          for x := W to cSrcStride - 1 do
            if sd[x] <> cPoison then
            begin
              Fail(Format('to op %d [%s]: src padding at %d changed to %.17g',
                [op, TierLabel(t), x, sd[x]]));
              exit;
            end;
        end;
      finally
        FreeMem(srcBase);
        FreeMem(dstBase);
      end;
    end;

    { exact alias: Dest and Src are the same buffer }
    aliasBuf := PDouble(GetMem(H * cDstStride * SizeOf(double) + 128));
    if aliasBuf = nil then raise Exception.Create('out of memory');
    try
      ad := PDouble((NativeUInt(aliasBuf) + 63) and not NativeUInt(63));
      for oi := 0 to High(cOps) do
      begin
        op := cOps[oi];
        proc := ToProcForOp(op);
        rOp := op;
        if rOp = 6 then rOp := 5;
        for y := 0 to H - 1 do
        begin
          dd := PDouble(PByte(ad) + NativeUInt(y) * NativeUInt(cDstStride * SizeOf(double)));
          for x := 0 to cDstStride - 1 do dd[x] := cPoison;
          for x := 0 to W - 1 do
            dd[x] := ToInput(op, ((y * W) + x + 0.5) / (W * H));
        end;
        proc(ad, cDstStride * SizeOf(double), ad, cDstStride * SizeOf(double), W, H);
        for y := 0 to H - 1 do
        begin
          dd := PDouble(PByte(ad) + NativeUInt(y) * NativeUInt(cDstStride * SizeOf(double)));
          for x := 0 to W - 1 do
          begin
            v := ToInput(op, ((y * W) + x + 0.5) / (W * H));
            expected := RefOp(rOp, v);
            got := dd[x];
            if not CompareValue('alias op ' + IntToStr(op), t, got, expected, 1e-12, 1e-12) then
              exit;
          end;
          for x := W to cDstStride - 1 do
            if dd[x] <> cPoison then
            begin
              Fail(Format('alias op %d [%s]: padding at %d changed to %.17g',
                [op, TierLabel(t), x, dd[x]]));
              exit;
            end;
        end;
      end;
    finally
      FreeMem(aliasBuf);
    end;
  end;
end;

procedure TTranscendentalTests.TestWidthTailAndPadding;
var
  b : TBuffer;
  t : TCPUInstrType;
  x, y : integer;
  p : PDouble;
begin
  SetExceptionMask(QuietFPUMask);
  for t := itFPU to itAVX512 do
  begin
    if not TierAvailable(t) then Continue;
    SetTier(t);
    if GetCurCPUInstrType <> t then Continue;
    b := NewBuffer;
    try
      for y := 0 to H - 1 do
      begin
        p := PDouble(PByte(b.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        for x := 0 to W - 1 do
          p[x] := (x + y) * 0.25;
      end;
      MatrixExp(b.Data, Stride * SizeOf(double), W, H);
      for y := 0 to H - 1 do
      begin
        p := PDouble(PByte(b.Data) + NativeUInt(y) * NativeUInt(Stride * SizeOf(double)));
        AssertEquals('padding untouched', 12345.0, p[W], 0.0);
        AssertEquals('padding untouched', -777.5, p[W + 1], 0.0);
      end;
    finally
      FreeBuffer(b);
    end;
  end;
end;

initialization
  RegisterTest(TTranscendentalTests);
end.
