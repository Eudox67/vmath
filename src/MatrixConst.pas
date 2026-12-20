// ###################################################################
// #### This file is part of the vmath project - a 64-bit, double-
// #### precision (mode objfpc) fork of mrMath:
// ####   https://github.com/mikerabat/mrmath
// ####
// #### Derived from mrMath. Copyright (c) 2011-2024, Michael R.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ####
// #### vmath is an independent fork and is not affiliated with,
// #### endorsed by, or supported by the mrMath project or its author.
// ###################################################################


unit MatrixConst;

// ##############################################
// #### Constants for the mathematic utilities
// ##############################################

interface

{$MODE OBJFPC}{$H+}

{$IF FPC_FULLVERSION > 30203}  
  {$MODESWITCH FUNCTIONREFERENCES}
  {$MODESWITCH ANONYMOUSFUNCTIONS}
  {$DEFINE ANONMETHODS}  
{$ENDIF}

uses SysUtils, Types;

type
  TLinEquResult = (leOk, leSingular);
  TSVDResult = (srOk, srNoConvergence);
  TCholeskyResult = (crOk, crNoPositiveDefinite);
  TLinEquProgress = procedure(Progress : Integer) of Object;
  TLinEquProgressWOObj = procedure(Progress : Integer);
  TMtxProgress = procedure(Sender : TObject; progress : integer) of Object;

 type
   TXMMArr = Array[0..1] of double;
   PXMMArr = ^TXMMArr;

   TYMMArr = Array[0..3] of double;
   PYMMArr = ^TYMMArr;

   TZMMArr = Array[0..7] of double;
   PZMMArr = ^TZMMArr;

   TMeanVarRec = record
     aMean : double;
     aVar : double;
   end;

   TComplex = record
     real : double;
     imag : double;
   end;
   PComplex = ^TComplex;
   TComplexDynArray = Array of TComplex;

   TConstPDoubleArr = Array[0..MaxInt div sizeof(double) - 1] of PDouble;
   PPConstDoubleArr = ^TConstPDoubleArr;

const cDefEpsilon : double = 1e-20;
      cMinusOne : double = -1;
      cOne : double = 1;
      cOnes : Array[0..1] of double = (1, 1);
      cDivBy2 : Array[0..1] of double = (0.5, 0.5);

      cSignBits : Array[0..1] of int64 = ($7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF);
      cSignBits4 : Array[0..3] of int64 = ($7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF);
      cNegMaxDouble : double = -1.7e+308;
      cMaxDouble : double = 1.7e+308;
      cMinDouble : double = 2.225E-307;
      cNegMinDouble : double = -2.225E-307;

const cNegMaxDoubles : Array[0..1] of double = (-1.7e+308, -1.7e+308);
      cMaxDoubles : Array[0..1] of double = (1.7e+308, 1.7e+308);
      cMulM1Bits : Array[0..1] of Int64 = ($8000000000000000, $0);
{ Double-precision transcendental kernel constants (Cephes/avx_mathfun style,
  coefficients fitted/validated in Double). }
      cDZero : double = 0.0;
      cDOne : double = 1.0;
      cDHalf : double = 0.5;
      cDTwo : double = 2.0;
      cDThird : double = 0.3333333333333333;
      cDLn2 : double = 0.6931471805599453;
      cDInvLn2 : double = 1.4426950408889634;
      cDInvLn10 : double = 0.43429448190325176;
      cDPi : double = 3.141592653589793;
      cDPiOver2 : double = 1.5707963267948966;
      cDPiOver4 : double = 0.7853981633974483;
      cDPiOver8 : double = 0.39269908169872414;
      cDTanPi8 : double = 0.41421356237309503;
      cDExpLn2Hi : double = 0.6931471803691238;
      cDExpLn2Lo : double = 1.9082149292705877e-10;
      cDExpOver : double = 709.782712893384;
      cDExpUnder : double = -745.1332191019412;
      cDExpMagic : double = 6755399441055744.0;
      cDLogMinNorm : double = 2.2250738585072014e-308;
      cDLogSubScale : double = 1.8014398509481984e+16;
      cDLogSqrt2 : double = 1.4142135623730951;
      cDLogLn2Hi : double = 0.6931471803691238;
      cDLogLn2Lo : double = 1.9082149292705877e-10;
      cDSinArgLimit : double = 16777216.0;
      cDTwoOverPi : double = 0.6366197723675814;
      cDPi2P0 : double = 1.570796325802803;
      cDPi2P1 : double = 9.920935808982456e-10;
      cDPi2P2 : double = -1.2177051780877821e-18;
      cDPi2P3 : double = 2.903855976732357e-28;
      cDExpC0 : double = 1.0;
      cDExpC1 : double = 1.0;
      cDExpC2 : double = 0.5;
      cDExpC3 : double = 0.16666666666666666;
      cDExpC4 : double = 0.041666666666666664;
      cDExpC5 : double = 0.008333333333333333;
      cDExpC6 : double = 0.001388888888888889;
      cDExpC7 : double = 0.0001984126984126984;
      cDExpC8 : double = 2.48015873015873e-05;
      cDExpC9 : double = 2.7557319223985893e-06;
      cDExpC10 : double = 2.755731922398589e-07;
      cDExpC11 : double = 2.505210838544172e-08;
      cDExpC12 : double = 2.08767569878681e-09;
      cDLogC0 : double = 1.0;
      cDLogC1 : double = 0.3333333333333333;
      cDLogC2 : double = 0.2;
      cDLogC3 : double = 0.14285714285714285;
      cDLogC4 : double = 0.1111111111111111;
      cDLogC5 : double = 0.09090909090909091;
      cDLogC6 : double = 0.07692307692307693;
      cDLogC7 : double = 0.06666666666666667;
      cDLogC8 : double = 0.058823529411764705;
      cDLogC9 : double = 0.05263157894736842;
      cDSinC0 : double = 1.0;
      cDSinC1 : double = -0.16666666666666666;
      cDSinC2 : double = 0.008333333333333333;
      cDSinC3 : double = -0.0001984126984126984;
      cDSinC4 : double = 2.7557319223985893e-06;
      cDSinC5 : double = -2.505210838544172e-08;
      cDSinC6 : double = 1.6059043836821613e-10;
      cDSinC7 : double = -7.647163731819816e-13;
      cDCosC0 : double = 1.0;
      cDCosC1 : double = -0.5;
      cDCosC2 : double = 0.041666666666666664;
      cDCosC3 : double = -0.001388888888888889;
      cDCosC4 : double = 2.48015873015873e-05;
      cDCosC5 : double = -2.755731922398589e-07;
      cDCosC6 : double = 2.08767569878681e-09;
      cDCosC7 : double = -1.1470745597729725e-11;
      cDCosC8 : double = 4.779477332387385e-14;
      cDAtanC0 : double = 1.0;
      cDAtanC1 : double = -0.3333333333333333;
      cDAtanC2 : double = 0.2;
      cDAtanC3 : double = -0.14285714285714285;
      cDAtanC4 : double = 0.1111111111111111;
      cDAtanC5 : double = -0.09090909090909091;
      cDAtanC6 : double = 0.07692307692307693;
      cDAtanC7 : double = -0.06666666666666667;
      cDAtanC8 : double = 0.058823529411764705;
      cDAtanC9 : double = -0.05263157894736842;
      cDAtanC10 : double = 0.047619047619047616;
      cDAtanC11 : double = -0.043478260869565216;
      cDAtanC12 : double = 0.04;
      cDAtanC13 : double = -0.037037037037037035;
      cDAtanC14 : double = 0.034482758620689655;
      cDAtanC15 : double = -0.03225806451612903;
      cDAtanC16 : double = 0.030303030303030304;
      cDAtanC17 : double = -0.02857142857142857;
      cDAtanC18 : double = 0.02702702702702703;
      cDAtanC19 : double = -0.02564102564102564;
      cDAbsMask8 : Array[0..7] of QWord = ($7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF);
      cDSignMask8 : Array[0..7] of QWord = ($8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000);
      cDSignBit8 : Array[0..7] of QWord = ($8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000, $8000000000000000);
      cDPosInf8 : Array[0..7] of QWord = ($7FF0000000000000, $7FF0000000000000, $7FF0000000000000, $7FF0000000000000, $7FF0000000000000, $7FF0000000000000, $7FF0000000000000, $7FF0000000000000);
      cDNegInf8 : Array[0..7] of QWord = ($FFF0000000000000, $FFF0000000000000, $FFF0000000000000, $FFF0000000000000, $FFF0000000000000, $FFF0000000000000, $FFF0000000000000, $FFF0000000000000);
      cDPosInf4 : Array[0..3] of QWord = ($7FF0000000000000, $7FF0000000000000, $7FF0000000000000, $7FF0000000000000);
      cDNegInf4 : Array[0..3] of QWord = ($FFF0000000000000, $FFF0000000000000, $FFF0000000000000, $FFF0000000000000);
      cDAbsMask4 : Array[0..3] of QWord = ($7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF, $7FFFFFFFFFFFFFFF);
      cDZero8 : Array[0..7] of QWord = (0,0,0,0,0,0,0,0);
      cDNan8 : Array[0..7] of QWord = ($7FF8000000000000, $7FF8000000000000, $7FF8000000000000, $7FF8000000000000, $7FF8000000000000, $7FF8000000000000, $7FF8000000000000, $7FF8000000000000);
      cDNan4 : Array[0..3] of QWord = ($7FF8000000000000, $7FF8000000000000, $7FF8000000000000, $7FF8000000000000);
      cDInt1023_8 : Array[0..7] of QWord = (1023,1023,1023,1023,1023,1023,1023,1023);
      cDInt3_8 : Array[0..7] of LongWord = (3,3,3,3,3,3,3,3);
      cDInt1_8 : Array[0..7] of LongWord = (1,1,1,1,1,1,1,1);
      cDInt2_8 : Array[0..7] of LongWord = (2,2,2,2,2,2,2,2);
      cDMagicBits8 : Array[0..7] of QWord = ($4330000000000000, $4330000000000000, $4330000000000000, $4330000000000000, $4330000000000000, $4330000000000000, $4330000000000000, $4330000000000000);
      cDInvMant8 : Array[0..7] of QWord = ($000FFFFFFFFFFFFF, $000FFFFFFFFFFFFF, $000FFFFFFFFFFFFF, $000FFFFFFFFFFFFF, $000FFFFFFFFFFFFF, $000FFFFFFFFFFFFF, $000FFFFFFFFFFFFF, $000FFFFFFFFFFFFF);
      cDExpMant8 : Array[0..7] of QWord = ($3FF0000000000000, $3FF0000000000000, $3FF0000000000000, $3FF0000000000000, $3FF0000000000000, $3FF0000000000000, $3FF0000000000000, $3FF0000000000000);
      cDPow52 : double = 4503599627370496.0;
      cDFiftyFour : double = 54.0;
      cDQuarter : double = 0.25;
      cDNegQuarter : double = -0.25;
      cDAsinhLarge : double = 1.0e150;
      cDNegTwo : double = -2.0;
      cDExpM1SmallLimit : double = 0.25;
      cDTanhC1 : double = 1.0;
      cDTanhC3 : double = -0.3333333333333333;
      cDTanhC5 : double = 0.13333333333333333;
      cDTanhC7 : double = -0.05396825396825397;
      cDTanhC9 : double = 0.021869488536155203;
      cDTanhC11 : double = -0.008863235529902197;
      cDTanhC13 : double = 0.003592128036572481;
      cDTanhC15 : double = -0.0014558343870513183;
      cDTanhC17 : double = 0.000590027440945586;
      cDTanhC19 : double = -0.00023912911424355248;
      cDSinhC1 : double = 1.0;
      cDSinhC3 : double = 0.16666666666666666;
      cDSinhC5 : double = 0.008333333333333333;
      cDSinhC7 : double = 0.0001984126984126984;
      cDSinhC9 : double = 2.7557319223985893e-06;
      cDSinhC11 : double = 2.505210838544172e-08;
      cDSinhC13 : double = 1.6059043836821613e-10;
      cDCoshC0 : double = 1.0;
      cDCoshC2 : double = 0.5;
      cDCoshC4 : double = 0.041666666666666664;
      cDCoshC6 : double = 0.001388888888888889;
      cDCoshC8 : double = 2.48015873015873e-05;
      cDCoshC10 : double = 2.755731922398589e-07;
      cDCoshC12 : double = 2.08767569878681e-09;
      cDCoshC14 : double = 1.1470745597729725e-11;
      cDExpMask8 : Array[0..7] of QWord = ($7FF, $7FF, $7FF, $7FF, $7FF, $7FF, $7FF, $7FF);
      cDExpMagicBits8 : Array[0..7] of QWord = ($4338000000000000, $4338000000000000, $4338000000000000, $4338000000000000, $4338000000000000, $4338000000000000, $4338000000000000, $4338000000000000);


type
  TEigenvalueConvergence = (qlOk, qlNoConverge, qlMatrixError);
  TEigenvalueEivecNormalize = ( enNone, enLen, enMaxVal ); // none, normalize to length 1, normalize to max = 1

type
  TMathOperationRes = (moSuccess, moFailure);

type
  TDynArrayofDoubleArray = Array of TDoubleDynArray;

type
  TConstDoubleArr = Array[0..MaxInt div sizeof(double) - 1] of double;
  PConstDoubleArr = ^TConstDoubleArr;

  TConstComplexArr = Array[0..MaxInt div sizeof(TComplex) - 1] of TComplex;
  PConstComplexArr = ^TConstComplexArr;

type
  TMatrixFunc = procedure(var Value : double);
  TMatrixObjFunc = procedure(var Value : double) of Object;
  TMatrixMtxRefFunc = procedure(var Value : double; const data : PDouble; LineWidth : NativeInt; x, y : NativeInt);
  TMatrixMtxRefObjFunc = procedure(var Value : double; const data : PDouble; LineWidth : NativeInt; x, y : NativeInt) of Object;

  TCplxMatrixFunc = procedure(var Value : TComplex);
  TCplxMatrixObjFunc = procedure(var Value : TComplex) of Object;
  TCplxMatrixMtxRefFunc = procedure(var Value : TComplex; const data : PComplex; LineWidth : NativeInt; x, y : NativeInt);
  TCplxMatrixMtxRefObjFunc = procedure(var Value : TComplex; const data : PComplex; LineWidth : NativeInt; x, y : NativeInt) of Object;


{.$DEFINE ANONMETHODS}

{$IFDEF ANONMETHODS}
  TMatrixFuncRef = reference to procedure(var Value : double);
  TMatrixMtxRefFuncRef = reference to procedure(var Value : double; const data : PDouble; LineWidth : NativeInt; x, y : NativeInt);

  TCplxMatrixFuncRef = reference to procedure(var Value : TComplex);
  TCplxMatrixMtxRefFuncRef = reference to procedure(var Value : TComplex; const data : PComplex; LineWidth : NativeInt; x, y : NativeInt);
{$ENDIF}

function ConvEQUProgress(value : TLinEquProgressWOObj) : TLinEquProgress;


// ###########################################
// #### Matrix multiplication constants
const cStrassenMinSize = 32;
      cCacheMtxSize = 256;
      cCacheBlkSize = 16;
      cSymEigSmallSize = 25;

{$I 'vMath_CPU.inc'}

type
  TMatrixMultDestOperation = (doNone, doAdd, doSub);


// ###########################################
// #### Creates a pointer to the x, y element of the given matrix (row major)
function GenPtr(const A : PDouble; incX, incY : NativeInt; const LineWidthA : NativeInt) : PDouble;
function GenPtrArr(const A : PDouble; incX, incY : NativeInt; const LineWidthA : NativeInt) : PConstDoubleArr;

// complex version
function CplxGenPtr(const A : PComplex; incX, incY : NativeInt; const LineWidthA : NativeInt) : PComplex; 
function CplxGenPtrArr(const A : PComplex; incX, incY : NativeInt; const LineWidthA : NativeInt) : PConstComplexArr; 


// ###########################################
// #### Sets the pointer to the next available 32bytes alligned address
// note: the function does not check if there is still enough memory allocated and left for this operation!
function AlignPtr32( A : Pointer ) : Pointer; 
function AlignPtr64( A : Pointer ) : Pointer; 

// ###########################################
// #### Complex init
function InitComplex( aReal, aImag : double ) : TComplex;

implementation

function InitComplex( aReal, aImag : double ) : TComplex;
begin
     Result.real := aReal;
     Result.imag := aImag;
end;

function GenPtr(const A : PDouble; incX, incY : NativeInt; const LineWidthA : NativeInt) : PDouble; 
begin
     Result := A;
     inc(Result, incX);
     inc(PByte(Result), incY*LineWidthA);
end;

function GenPtrArr(const A : PDouble; incX, incY : NativeInt; const LineWidthA : NativeInt) : PConstDoubleArr;
begin
     Result := PConstDoubleArr(A);
     Result := @Result^[incX];
     inc(PByte(Result), incY*LineWidthA);
end;

function CplxGenPtr(const A : PComplex; incX, incY : NativeInt; const LineWidthA : NativeInt) : PComplex; 
begin
     Result := A;
     inc(Result, incX);
     inc(PByte(Result), incY*LineWidthA);
end;

function CplxGenPtrArr(const A : PComplex; incX, incY : NativeInt; const LineWidthA : NativeInt) : PConstComplexArr; 
begin
     Result := PConstComplexArr(A);
     Result := @Result^[incX];
     inc(PByte(Result), incY*LineWidthA);
end;

function AlignPtr32( A : Pointer ) : Pointer;
begin
     Result := A;
     if (NativeUint(A) and $1F) <> 0 then
        Result := Pointer( NativeUint(Result) + $20 - NativeUint(Result) and $1F );
end;

function AlignPtr64( A : Pointer ) : Pointer;
begin
     Result := A;
     if (NativeUint(A) and $3F) <> 0 then
        Result := Pointer( NativeUint(Result) + $40 - NativeUint(Result) and $3F );
end;

function ConvEQUProgress(value : TLinEquProgressWOObj) : TLinEquProgress;
var meth : TMethod;
begin
     meth.Data := nil;
     meth.Code := Pointer(@Value);

     Result := TLinEquProgress(meth);
end;

end.
