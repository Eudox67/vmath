// ###########################################################
// #### vmath - double-precision matrix and numerical library
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###########################################################
// BlockSizeSetup: the block-size calibration unit.
//
// Its deterministic surface is small and IS public contract:
//   - the ten exported block sizes other units start from (CholBlockSize = 32
//     is what LinAlgCholesky uses for pnlSize = 0, BlockMultMemSize is what
//     the blocked mult allocates its workspace with),
//   - BlockMultMemSize = 4 * blk^2 * sizeof(double) and
//     CplxBlockMultMemSize = 2 * BlockMultMemSize,
//   - SetupBlockedMatrixMultSize, a timing binary search whose RESULT is a
//     block size in [max(QRBlockSize, QRMultBlockSize, SVDBlockSize,
//     CholBlockSize), 2048] and a multiple of 16 (0.8 s).
//
// What this unit does NOT cover, and why (measured 2026-12-31): a full
// campaign is 83 mutants and kills 14 (16.9%) - the ten exported defaults
// (nine mutants), BlockMultMemSize, CplxBlockMultMemSize, the two invariant
// breaks in SetupBlockedMatrixMultSize (x - x mod 16 -> + and mod 16 ->
// mod 17) and one timeout (maxSize - minSize -> maxSize + minSize, an endless
// search). The 69 survivors sit inside the timing calibration: the Check*
// wall-clock helpers (21), SetupBlockedMatrixMultSize's search bounds and
// comparisons (12), SetupOptBlockMatrixSize (24, which alone costs 13.3 s per
// call because it benchmarks 1024x1024 products in a coarse and a fine scan),
// the private SetupInitVars random fill (10) and the two timing constants
// cMatrixMaxTestSize / cNumIter (2). A mutation there
// changes a wall-clock-derived choice, not an answer, so no assertion can pin
// it - the unit is measured, not gate-able, and none of the 69 is claimed as
// an equivalent. The invariant test on SetupBlockedMatrixMultSize still runs
// that whole path once (0.8 s).
unit TestBlockSizeSetup;

{$MODE OBJFPC}{$H+}

interface

uses
  SysUtils, fpcunit, testregistry, BlockSizeSetup;

type
  TBlockSizeSetupTests = class(TTestCase)
  published
    procedure TestDefaultBlockSizes;
    procedure TestBlockMultMemSize;
    procedure TestCplxBlockMultMemSize;
    procedure TestSetupBlockedMatrixMultSizeInvariants;
  end;

implementation

const
  cDefaultBlockedMatrixMultSize = 512;

{ The values every other unit starts from. Nothing in vmath calls the two
  Setup* calibrators, so these hold until a caller runs one. }
procedure TBlockSizeSetupTests.TestDefaultBlockSizes;
begin
  AssertEquals('BlockMatrixCacheSize', 128, BlockMatrixCacheSize);
  AssertEquals('BlockedMatrixMultSize', 512, BlockedMatrixMultSize);
  AssertEquals('BlockedVectorMatrixMultSize', 128 * 128, BlockedVectorMatrixMultSize);
  AssertEquals('QRBlockSize', 32, QRBlockSize);
  AssertEquals('QRMultBlockSize', 128, QRMultBlockSize);
  AssertEquals('CholBlockSize', 32, CholBlockSize);
  AssertEquals('SVDBlockSize', 32, SVDBlockSize);
  AssertEquals('HessBlockSize', 32, HessBlockSize);
  AssertEquals('HessMultBlockSize', 128, HessMultBlockSize);
  AssertEquals('SymEigBlockSize', 32, SymEigBlockSize);
end;

{ BlockMultMemSize is the workspace the blocked multiplication allocates: it
  must be 4 * blk^2 doubles - too small is a heap overwrite. }
procedure TBlockSizeSetupTests.TestBlockMultMemSize;
const
  Sizes : array[0..5] of integer = (1, 2, 4, 8, 16, 32);
  Expect : array[0..5] of integer = (32, 128, 512, 2048, 8192, 32768);
var
  i : integer;
begin
  for i := 0 to High(Sizes) do
  begin
    AssertEquals(Format('BlockMultMemSize(%d)', [Sizes[i]]), Expect[i],
      BlockMultMemSize(Sizes[i]));
    AssertEquals(Format('BlockMultMemSize(%d) = 4*blk^2*8', [Sizes[i]]),
      4 * Sizes[i] * Sizes[i] * SizeOf(double), BlockMultMemSize(Sizes[i]));
  end;
  AssertEquals('BlockMultMemSize(0)', 0, BlockMultMemSize(0));
end;

{ The complex variant is exactly twice the real one. }
procedure TBlockSizeSetupTests.TestCplxBlockMultMemSize;
const
  Sizes : array[0..4] of integer = (1, 4, 8, 16, 32);
  Expect : array[0..4] of integer = (64, 1024, 4096, 16384, 65536);
var
  i : integer;
begin
  for i := 0 to High(Sizes) do
  begin
    AssertEquals(Format('CplxBlockMultMemSize(%d)', [Sizes[i]]), Expect[i],
      CplxBlockMultMemSize(Sizes[i]));
    AssertEquals(Format('CplxBlockMultMemSize(%d) = 2 * BlockMultMemSize', [Sizes[i]]),
      2 * BlockMultMemSize(Sizes[i]), CplxBlockMultMemSize(Sizes[i]));
  end;
  AssertEquals('CplxBlockMultMemSize(0)', 0, CplxBlockMultMemSize(0));
end;

{ SetupBlockedMatrixMultSize is a timing binary search for the break-even
  point between the plain and the blocked product. The chosen value is not
  reproducible, but its shape is: the search runs between 0 and 2048, rounds
  down to a multiple of 16 (`x - x mod 16`), floors at 32, and finally takes
  the maximum with QRBlockSize, QRMultBlockSize, SVDBlockSize and
  CholBlockSize - so the result is a multiple of 16, at least 128 and at most
  2048. The default is restored afterwards so the rest of the suite is not
  affected. }
procedure TBlockSizeSetupTests.TestSetupBlockedMatrixMultSizeInvariants;
var
  v : integer;
begin
  try
    SetupBlockedMatrixMultSize;
    v := BlockedMatrixMultSize;
    AssertTrue(Format('BlockedMatrixMultSize = %d, expected a multiple of 16', [v]),
      (v mod 16) = 0);
    AssertTrue(Format('BlockedMatrixMultSize = %d, expected >= 128', [v]), v >= 128);
    AssertTrue(Format('BlockedMatrixMultSize = %d, expected >= QRMultBlockSize', [v]),
      v >= QRMultBlockSize);
    AssertTrue(Format('BlockedMatrixMultSize = %d, expected >= QRBlockSize', [v]),
      v >= QRBlockSize);
    AssertTrue(Format('BlockedMatrixMultSize = %d, expected >= SVDBlockSize', [v]),
      v >= SVDBlockSize);
    AssertTrue(Format('BlockedMatrixMultSize = %d, expected >= CholBlockSize', [v]),
      v >= CholBlockSize);
    AssertTrue(Format('BlockedMatrixMultSize = %d, expected <= 2048', [v]), v <= 2048);
  finally
    BlockedMatrixMultSize := cDefaultBlockedMatrixMultSize;
  end;
end;

initialization
  RegisterTest(TBlockSizeSetupTests);
end.
