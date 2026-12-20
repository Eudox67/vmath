// ###################################################################
// #### This file is part of the vmath project - a 64-bit, double-
// #### precision (mode objfpc) fork of mrMath:
// ####   https://github.com/mikerabat/mrmath
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###################################################################
unit AVX512MatrixTranscendentalOperationsx64;

// ############################################################
// #### Hand-written AVX-512 (8 x double) transcendental kernels
// ############################################################
//
// One contiguous row per call. Width must be a positive multiple of 8; the
// dispatcher in MatrixASMStubSwitch computes the remaining columns with the
// scalar reference. Loads and stores are unaligned (vmovupd), so no alignment
// is a precondition. Dest and Src may be the same pointer.
//
//   Exp: exp(x) with Cody-Waite reduction, degree-12 Taylor polynomial on the
//        reduced argument and vscalefpd for the power of two. Overflows to
//        +Inf, underflows to 0, NaN propagates.
//   Log: natural log, exponent extraction and (m-1)/(m+1) atanh series.
//        Zero -> -Inf, negative/NaN -> NaN, +Inf -> +Inf, subnormals are
//        scaled by 2^54 before the exponent is read.
//   SinCos: four-part Cody-Waite pi/2 reduction, degree-15/16 polynomials,
//        quadrant selection on the low two bits of the rounded quadrant.
//        Valid for |x| <= 2^24 (the dispatcher falls back to scalar beyond
//        that limit and for Inf).
//   Atan: |x| > 1 and > tan(pi/8) reductions plus a 20-term atanh series.
//
// The x87/SSE floating point exceptions are masked for the duration of each
// call (the caller's MXCSR is restored on exit) because vcvttpd2dq raises on
// NaN/Inf when exceptions are unmasked.

interface

{$MODE OBJFPC}{$H+}

{$I 'vMath_CPU.inc'}

uses MatrixConst;

procedure AVX512MatrixExpRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixLogRow(Dest, Src : PDouble; Width : NativeInt); assembler;
// SinDest / CosDest may be nil to request only the other output.
procedure AVX512MatrixSinCosRow(SinDest, CosDest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixTanRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixTanhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixSinhCoshRow(SinhDest, CosDest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixExpm1Row(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixLog1pRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixAtanhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixAsinhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixAcoshRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVX512MatrixAtanRow(Dest, Src : PDouble; Width : NativeInt); assembler;
// atan2(Y, X); Dest may alias Y or X.
procedure AVX512MatrixAtan2Row(Dest, Y, X : PDouble; Width : NativeInt); assembler;

implementation

procedure AVX512MatrixExpRow(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = dest, rdx = src, r8 = width (number of doubles)

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm0, [rdx + rax]          // x
      vmovapd zmm1, zmm0
      vbroadcastsd zmm15, [rip + cDExpUnder]
      vmaxpd zmm1, zmm1, zmm15
      vbroadcastsd zmm15, [rip + cDExpOver]
      vminpd zmm1, zmm1, zmm15           // clamped x for computation

      vbroadcastsd zmm2, [rip + cDInvLn2]
      vmulpd zmm2, zmm1, zmm2
      vbroadcastsd zmm3, [rip + cDExpMagic]
      vaddpd zmm2, zmm2, zmm3
      vsubpd zmm4, zmm2, zmm3            // n (integer, as double)

      vbroadcastsd zmm5, [rip + cDExpLn2Hi]
      vmulpd zmm5, zmm4, zmm5
      vsubpd zmm1, zmm1, zmm5
      vbroadcastsd zmm5, [rip + cDExpLn2Lo]
      vmulpd zmm5, zmm4, zmm5
      vsubpd zmm1, zmm1, zmm5            // r

      vbroadcastsd zmm2, [rip + cDExpC12]
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC11]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC10]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC9]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC8]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC7]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC6]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC5]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC4]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC3]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC2]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC1]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC0]
      vaddpd zmm2, zmm2, zmm5

      vscalefpd zmm2, zmm2, zmm4         // p * 2^n

      // special values from the original argument (zmm0 intact)
      vbroadcastsd zmm15, [rip + cDExpOver]
      vcmppd k1, zmm0, zmm15, 14         // x > over
      vbroadcastsd zmm15, [rip + cDExpUnder]
      vcmppd k2, zmm0, zmm15, 1          // x < under
      vcmppd k3, zmm0, zmm0, 3           // unordered (NaN)
      vxorpd zmm6, zmm6, zmm6
      vmovapd zmm2{k2}, zmm6
      vmovupd zmm15, [rip + cDPosInf8]
      vmovapd zmm2{k1}, zmm15
      vaddpd zmm0, zmm0, zmm0
      vmovapd zmm2{k3}, zmm0

      vmovupd [rcx + rax], zmm2
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixLogRow(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm0, [rdx + rax]          // original x
      vmovupd zmm1, [rip + cDAbsMask8]
      vandpd zmm1, zmm0, zmm1            // y = |x|

      vbroadcastsd zmm15, [rip + cDLogMinNorm]
      vcmppd k1, zmm1, zmm15, 1          // subnormal
      vbroadcastsd zmm15, [rip + cDLogSubScale]
      vmulpd zmm4, zmm1, zmm15
      vmovapd zmm1{k1}, zmm4             // scaled y

      vpsrlq zmm2, zmm1, 52
      vpandq zmm2, zmm2, [rip + cDExpMask8]
      vpsubq zmm2, zmm2, [rip + cDInt1023_8]
      vpaddq zmm2, zmm2, [rip + cDExpMagicBits8]
      vbroadcastsd zmm15, [rip + cDExpMagic]
      vsubpd zmm2, zmm2, zmm15           // e as double
      vbroadcastsd zmm15, [rip + cDFiftyFour]
      vsubpd zmm4, zmm2, zmm15
      vmovapd zmm2{k1}, zmm4             // e -= 54 for scaled subnormal

      vpandq zmm3, zmm1, [rip + cDInvMant8]
      vporq zmm3, zmm3, [rip + cDExpMant8]  // m in [1,2)

      vbroadcastsd zmm15, [rip + cDLogSqrt2]
      vcmppd k2, zmm3, zmm15, 14         // m > sqrt2
      vbroadcastsd zmm15, [rip + cDHalf]
      vmulpd zmm4, zmm3, zmm15
      vmovapd zmm3{k2}, zmm4             // m /= 2
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm4, zmm2, zmm15
      vmovapd zmm2{k2}, zmm4             // e += 1

      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm4, zmm3, zmm15           // m - 1
      vaddpd zmm5, zmm3, zmm15           // m + 1
      vdivpd zmm4, zmm4, zmm5            // z = (m-1)/(m+1)
      vmulpd zmm5, zmm4, zmm4            // z^2

      vbroadcastsd zmm6, [rip + cDLogC9]
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC8]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC7]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC6]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC5]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC4]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC3]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC2]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC1]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC0]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm4            // z * poly
      vaddpd zmm6, zmm6, zmm6            // 2*z*poly

      vbroadcastsd zmm15, [rip + cDLogLn2Hi]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7
      vbroadcastsd zmm15, [rip + cDLogLn2Lo]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7

      // special values
      vxorpd zmm15, zmm15, zmm15
      vcmppd k1, zmm0, zmm15, 0          // x == 0 (also -0)
      vcmppd k2, zmm0, zmm15, 1          // x < 0
      vcmppd k3, zmm0, zmm0, 3           // NaN
      vmovupd zmm15, [rip + cDPosInf8]
      vcmppd k4, zmm0, zmm15, 0          // +Inf
      vmovupd zmm15, [rip + cDNegInf8]
      vmovapd zmm6{k1}, zmm15
      vmovupd zmm15, [rip + cDPosInf8]
      vmovapd zmm6{k4}, zmm15
      vaddpd zmm4, zmm0, zmm0
      vmovapd zmm6{k3}, zmm4
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm6{k2}, zmm15

      vmovupd [rcx + rax], zmm6
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixSinCosRow(SinDest, CosDest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r9, rcx;
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = SinDest, rdx = CosDest, r8 = Src, r9 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r10, r9;
   shl r10, 3;
   test r10, r10;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm0, [r8 + rax]           // x

      vbroadcastsd zmm2, [rip + cDTwoOverPi]
      vmulpd zmm2, zmm0, zmm2
      vbroadcastsd zmm3, [rip + cDExpMagic]
      vaddpd zmm2, zmm2, zmm3
      vsubpd zmm2, zmm2, zmm3            // q as double
      vcvttpd2dq ymm8, zmm2              // q as int32

      vbroadcastsd zmm5, [rip + cDPi2P0]
      vmulpd zmm5, zmm2, zmm5
      vsubpd zmm1, zmm0, zmm5
      vbroadcastsd zmm5, [rip + cDPi2P1]
      vmulpd zmm5, zmm2, zmm5
      vsubpd zmm1, zmm1, zmm5
      vbroadcastsd zmm5, [rip + cDPi2P2]
      vmulpd zmm5, zmm2, zmm5
      vsubpd zmm1, zmm1, zmm5
      vbroadcastsd zmm5, [rip + cDPi2P3]
      vmulpd zmm5, zmm2, zmm5
      vsubpd zmm1, zmm1, zmm5            // r

      vmulpd zmm3, zmm1, zmm1            // r^2

      // sin polynomial: r * (C0 + C1 r^2 + ... + C7 r^14)
      vbroadcastsd zmm6, [rip + cDSinC7]
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC6]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC5]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC4]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC3]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC2]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC1]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC0]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm1            // sin(r)

      // cos polynomial: C0 + C1 r^2 + ... + C8 r^16
      vbroadcastsd zmm7, [rip + cDCosC8]
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC7]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC6]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC5]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC4]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC3]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC2]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC1]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC0]
      vaddpd zmm7, zmm7, zmm5            // cos(r)

      // quadrant masks from q & 3
      vpandd ymm8, ymm8, [rip + cDInt3_8]
      vptestmd k1, ymm8, [rip + cDInt1_8]   // odd quadrant
      vptestmd k2, ymm8, [rip + cDInt2_8]   // bit 1 set
      kxorq k3, k1, k2                      // cos sign negative

      // sin = odd ? cos : sin; sign flips when bit1 set
      vmovapd zmm2, zmm6
      vmovapd zmm2{k1}, zmm7
      vmovupd zmm9, [rip + cDSignMask8]
      vxorpd zmm5, zmm2, zmm9
      vmovapd zmm2{k2}, zmm5

      // cos = odd ? sin : cos; sign flips when bit1 xor bit0
      vmovapd zmm4, zmm7
      vmovapd zmm4{k1}, zmm6
      vxorpd zmm5, zmm4, zmm9
      vmovapd zmm4{k3}, zmm5

      test rdx, rdx
      jz @@skipcos
      vmovupd [rdx + rax], zmm4
      @@skipcos:
      test rcx, rcx
      jz @@skipsin
      vmovupd [rcx + rax], zmm2
      @@skipsin:
      add rax, 64;
      cmp rax, r10;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixAtanRow(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm0, [rdx + rax]          // x
      vmovupd zmm9, [rip + cDSignMask8]
      vandpd zmm2, zmm0, zmm9            // sign bits
      vmovupd zmm1, [rip + cDAbsMask8]
      vandpd zmm1, zmm0, zmm1            // a = |x|

      vbroadcastsd zmm15, [rip + cDOne]
      vcmppd k1, zmm1, zmm15, 14         // a > 1
      vbroadcastsd zmm15, [rip + cDOne]
      vdivpd zmm3, zmm15, zmm1           // 1/a
      vmovapd zmm1{k1}, zmm3             // u

      vbroadcastsd zmm15, [rip + cDTanPi8]
      vcmppd k2, zmm1, zmm15, 14         // u > tan(pi/8)

      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm4, zmm1, zmm15
      vaddpd zmm5, zmm1, zmm15
      vdivpd zmm4, zmm4, zmm5            // (u-1)/(u+1)
      vmovapd zmm1{k2}, zmm4             // v

      vmulpd zmm5, zmm1, zmm1            // z = v^2

      vbroadcastsd zmm6, [rip + cDAtanC19]
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC18]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC17]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC16]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC15]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC14]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC13]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC12]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC11]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC10]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC9]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC8]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC7]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC6]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC5]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC4]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC3]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC2]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC1]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC0]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm1            // atan(v)

      vbroadcastsd zmm15, [rip + cDPiOver4]
      vaddpd zmm3, zmm6, zmm15
      vmovapd zmm6{k2}, zmm3             // pi/4 + atan(v) when upper

      vbroadcastsd zmm15, [rip + cDPiOver2]
      vsubpd zmm3, zmm15, zmm6
      vmovapd zmm6{k1}, zmm3             // pi/2 - res when |x| > 1

      vorpd zmm6, zmm6, zmm2             // restore argument sign
      vmovupd [rcx + rax], zmm6
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixAtan2Row(Dest, Y, X : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r9, rcx;
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = Dest, rdx = Y, r8 = X, r9 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r10, r9;
   shl r10, 3;
   test r10, r10;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm0, [r8 + rax]           // x
      vmovupd zmm1, [rdx + rax]          // y
      vmovupd zmm14, [rip + cDSignMask8]
      vandpd zmm8, zmm0, zmm14           // sign(x)
      vandpd zmm9, zmm1, zmm14           // sign(y)
      vandpd zmm2, zmm0, [rip + cDAbsMask8]  // ax
      vandpd zmm3, zmm1, [rip + cDAbsMask8]  // ay

      vminpd zmm4, zmm2, zmm3            // m
      vmaxpd zmm5, zmm2, zmm3            // M
      vdivpd zmm4, zmm4, zmm5            // z = m/M

      // both infinite -> z = 1
      vmovupd zmm15, [rip + cDPosInf8]
      vcmppd k1, zmm2, zmm15, 0
      vcmppd k6, zmm3, zmm15, 0
      kandq k1, k1, k6
      vbroadcastsd zmm15, [rip + cDOne]
      vmovapd zmm4{k1}, zmm15

      // both zero -> handled at the end
      vxorpd zmm15, zmm15, zmm15
      vcmppd k2, zmm5, zmm15, 0

      // atan(z), z in [0,1]
      vbroadcastsd zmm15, [rip + cDTanPi8]
      vcmppd k3, zmm4, zmm15, 14         // z > tan(pi/8)
      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm6, zmm4, zmm15
      vaddpd zmm7, zmm4, zmm15
      vdivpd zmm6, zmm6, zmm7
      vmovapd zmm4{k3}, zmm6             // v
      vmulpd zmm5, zmm4, zmm4            // v^2

      vbroadcastsd zmm6, [rip + cDAtanC19]
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC18]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC17]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC16]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC15]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC14]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC13]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC12]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC11]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC10]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC9]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC8]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC7]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC6]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC5]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC4]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC3]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC2]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC1]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDAtanC0]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm4            // atan(v)

      vbroadcastsd zmm15, [rip + cDPiOver4]
      vaddpd zmm7, zmm6, zmm15
      vmovapd zmm6{k3}, zmm7             // + pi/4 when upper

      vcmppd k4, zmm2, zmm3, 1           // ax < ay
      vbroadcastsd zmm15, [rip + cDPiOver2]
      vsubpd zmm7, zmm15, zmm6
      vmovapd zmm6{k4}, zmm7

      vxorpd zmm15, zmm15, zmm15
      vcmppd k5, zmm0, zmm15, 1          // x < 0
      vbroadcastsd zmm15, [rip + cDPi]
      vsubpd zmm7, zmm15, zmm6
      vmovapd zmm6{k5}, zmm7

      vorpd zmm6, zmm6, zmm9             // sign of y

      // x == 0 and y == 0: +0/-0 if x is +0, +/-pi if x is -0
      vptestmq k6, zmm8, zmm8
      vxorpd zmm7, zmm7, zmm7
      vbroadcastsd zmm15, [rip + cDPi]
      vmovapd zmm7{k6}, zmm15
      vorpd zmm7, zmm7, zmm9
      vmovapd zmm6{k2}, zmm7

      // NaN propagation
      vcmppd k7, zmm0, zmm0, 3
      vcmppd k6, zmm1, zmm1, 3
      korq k7, k7, k6
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm6{k7}, zmm15

      vmovupd [rcx + rax], zmm6
      add rax, 64;
      cmp rax, r10;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;
procedure AVX512MatrixTanRow(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = Dest, rdx = Src, r8 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm0, [rdx + rax]           // x

      vbroadcastsd zmm2, [rip + cDTwoOverPi]
      vmulpd zmm2, zmm0, zmm2
      vbroadcastsd zmm3, [rip + cDExpMagic]
      vaddpd zmm2, zmm2, zmm3
      vsubpd zmm2, zmm2, zmm3            // q as double
      vcvttpd2dq ymm8, zmm2              // q as int32

      vbroadcastsd zmm5, [rip + cDPi2P0]
      vmulpd zmm5, zmm2, zmm5
      vsubpd zmm1, zmm0, zmm5
      vbroadcastsd zmm5, [rip + cDPi2P1]
      vmulpd zmm5, zmm2, zmm5
      vsubpd zmm1, zmm1, zmm5
      vbroadcastsd zmm5, [rip + cDPi2P2]
      vmulpd zmm5, zmm2, zmm5
      vsubpd zmm1, zmm1, zmm5
      vbroadcastsd zmm5, [rip + cDPi2P3]
      vmulpd zmm5, zmm2, zmm5
      vsubpd zmm1, zmm1, zmm5            // r

      vmulpd zmm3, zmm1, zmm1            // r^2

      // sin polynomial: r * (C0 + C1 r^2 + ... + C7 r^14)
      vbroadcastsd zmm6, [rip + cDSinC7]
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC6]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC5]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC4]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC3]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC2]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC1]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm3
      vbroadcastsd zmm5, [rip + cDSinC0]
      vaddpd zmm6, zmm6, zmm5
      vmulpd zmm6, zmm6, zmm1            // sin(r)

      // cos polynomial: C0 + C1 r^2 + ... + C8 r^16
      vbroadcastsd zmm7, [rip + cDCosC8]
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC7]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC6]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC5]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC4]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC3]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC2]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC1]
      vaddpd zmm7, zmm7, zmm5
      vmulpd zmm7, zmm7, zmm3
      vbroadcastsd zmm5, [rip + cDCosC0]
      vaddpd zmm7, zmm7, zmm5            // cos(r)

      // quadrant masks from q & 3
      vpandd ymm8, ymm8, [rip + cDInt3_8]
      vptestmd k1, ymm8, [rip + cDInt1_8]   // odd quadrant
      vptestmd k2, ymm8, [rip + cDInt2_8]   // bit 1 set
      kxorq k3, k1, k2                      // cos sign negative

      // sin = odd ? cos : sin; sign flips when bit1 set
      vmovapd zmm2, zmm6
      vmovapd zmm2{k1}, zmm7
      vmovupd zmm9, [rip + cDSignMask8]
      vxorpd zmm5, zmm2, zmm9
      vmovapd zmm2{k2}, zmm5

      // cos = odd ? sin : cos; sign flips when bit1 xor bit0
      vmovapd zmm4, zmm7
      vmovapd zmm4{k1}, zmm6
      vxorpd zmm5, zmm4, zmm9
      vmovapd zmm4{k3}, zmm5

      vdivpd zmm2, zmm2, zmm4
      vmovupd [rcx + rax], zmm2
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVX512MatrixTanhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = Dest, rdx = Src, r8 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm0, [rdx + rax]          // x
      vmovupd zmm15, [rip + cDSignMask8]
      vandpd zmm11, zmm0, zmm15          // sign bits
      vandpd zmm10, zmm0, [rip + cDAbsMask8]  // ax

      // e = exp(-2*ax), clamped at the underflow threshold
      vbroadcastsd zmm15, [rip + cDNegTwo]
      vmulpd zmm1, zmm10, zmm15
      vbroadcastsd zmm15, [rip + cDExpUnder]
      vmaxpd zmm1, zmm1, zmm15           // xc

      vbroadcastsd zmm2, [rip + cDInvLn2]
      vmulpd zmm2, zmm1, zmm2
      vbroadcastsd zmm3, [rip + cDExpMagic]
      vaddpd zmm2, zmm2, zmm3
      vsubpd zmm4, zmm2, zmm3            // n

      vbroadcastsd zmm5, [rip + cDExpLn2Hi]
      vmulpd zmm5, zmm4, zmm5
      vsubpd zmm1, zmm1, zmm5
      vbroadcastsd zmm5, [rip + cDExpLn2Lo]
      vmulpd zmm5, zmm4, zmm5
      vsubpd zmm1, zmm1, zmm5            // r

      vbroadcastsd zmm2, [rip + cDExpC12]
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC11]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC10]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC9]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC8]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC7]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC6]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC5]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC4]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC3]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC2]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC1]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC0]
      vaddpd zmm2, zmm2, zmm5
      vscalefpd zmm6, zmm2, zmm4         // e = p * 2^n

      // normal-range formula: 1 - 2e/(1+e)
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm7, zmm6, zmm15
      vaddpd zmm8, zmm6, zmm6
      vdivpd zmm8, zmm8, zmm7
      vsubpd zmm9, zmm15, zmm8           // result for |x| >= 0.25

      // small-argument series on |x|: x * (C1 + C3 z + ... + C19 z^9)
      vbroadcastsd zmm15, [rip + cDQuarter]
      vminpd zmm14, zmm10, zmm15         // axs = min(ax, 0.25)
      vmulpd zmm12, zmm14, zmm14         // z = axs^2
      vbroadcastsd zmm13, [rip + cDTanhC19]
      vbroadcastsd zmm15, [rip + cDTanhC17]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDTanhC15]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDTanhC13]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDTanhC11]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDTanhC9]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDTanhC7]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDTanhC5]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDTanhC3]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDTanhC1]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vmulpd zmm13, zmm13, zmm14         // series

      vbroadcastsd zmm15, [rip + cDQuarter]
      vcmppd k1, zmm10, zmm15, 1         // ax < 0.25
      vmovapd zmm9{k1}, zmm13
      vorpd zmm9, zmm9, zmm11            // copy sign of x

      vcmppd k2, zmm0, zmm0, 3           // NaN
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm9{k2}, zmm15

      vmovupd [rcx + rax], zmm9
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVX512MatrixSinhCoshRow(SinhDest, CosDest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r9, rcx;
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = SinhDest, rdx = CosDest, r8 = Src, r9 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r10, r9;
   shl r10, 3;
   test r10, r10;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm0, [r8 + rax]           // x
      vmovupd zmm15, [rip + cDSignMask8]
      vandpd zmm11, zmm0, zmm15          // sign(x)
      vandpd zmm10, zmm0, [rip + cDAbsMask8]  // ax

      // e = exp(ax), upper-clamped; the over-range lanes are set to Inf later
      vbroadcastsd zmm15, [rip + cDExpOver]
      vminpd zmm1, zmm10, zmm15          // xc

      vbroadcastsd zmm2, [rip + cDInvLn2]
      vmulpd zmm2, zmm1, zmm2
      vbroadcastsd zmm3, [rip + cDExpMagic]
      vaddpd zmm2, zmm2, zmm3
      vsubpd zmm4, zmm2, zmm3            // n

      vbroadcastsd zmm5, [rip + cDExpLn2Hi]
      vmulpd zmm5, zmm4, zmm5
      vsubpd zmm1, zmm1, zmm5
      vbroadcastsd zmm5, [rip + cDExpLn2Lo]
      vmulpd zmm5, zmm4, zmm5
      vsubpd zmm1, zmm1, zmm5            // r

      vbroadcastsd zmm2, [rip + cDExpC12]
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC11]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC10]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC9]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC8]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC7]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC6]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC5]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC4]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC3]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC2]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC1]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC0]
      vaddpd zmm2, zmm2, zmm5
      vscalefpd zmm6, zmm2, zmm4         // e

      vbroadcastsd zmm15, [rip + cDOne]
      vdivpd zmm7, zmm15, zmm6           // 1/e
      vbroadcastsd zmm15, [rip + cDHalf]
      vsubpd zmm8, zmm6, zmm7
      vmulpd zmm8, zmm8, zmm15           // sinh normal
      vaddpd zmm9, zmm6, zmm7
      vmulpd zmm9, zmm9, zmm15           // cosh normal

      // small-argument series for |x| < 0.5
      vbroadcastsd zmm15, [rip + cDHalf]
      vminpd zmm14, zmm10, zmm15         // axs
      vmulpd zmm12, zmm14, zmm14         // z

      vbroadcastsd zmm13, [rip + cDSinhC13]
      vbroadcastsd zmm15, [rip + cDSinhC11]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDSinhC9]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDSinhC7]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDSinhC5]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDSinhC3]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vbroadcastsd zmm15, [rip + cDSinhC1]
      vmulpd zmm13, zmm13, zmm12
      vaddpd zmm13, zmm13, zmm15
      vmulpd zmm13, zmm13, zmm14         // sinh series

      vbroadcastsd zmm7, [rip + cDCoshC14]
      vbroadcastsd zmm15, [rip + cDCoshC12]
      vmulpd zmm7, zmm7, zmm12
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDCoshC10]
      vmulpd zmm7, zmm7, zmm12
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDCoshC8]
      vmulpd zmm7, zmm7, zmm12
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDCoshC6]
      vmulpd zmm7, zmm7, zmm12
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDCoshC4]
      vmulpd zmm7, zmm7, zmm12
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDCoshC2]
      vmulpd zmm7, zmm7, zmm12
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDCoshC0]
      vmulpd zmm7, zmm7, zmm12
      vaddpd zmm7, zmm7, zmm15           // cosh series

      vbroadcastsd zmm15, [rip + cDHalf]
      vcmppd k1, zmm10, zmm15, 1         // ax < 0.5
      vmovapd zmm8{k1}, zmm13
      vmovapd zmm9{k1}, zmm7

      vbroadcastsd zmm15, [rip + cDExpOver]
      vcmppd k2, zmm10, zmm15, 14        // ax > over -> Infinity
      vmovupd zmm15, [rip + cDPosInf8]
      vmovapd zmm8{k2}, zmm15
      vmovapd zmm9{k2}, zmm15

      vorpd zmm8, zmm8, zmm11            // sign of x for sinh

      vcmppd k3, zmm0, zmm0, 3           // NaN
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm8{k3}, zmm15
      vmovapd zmm9{k3}, zmm15

      test rdx, rdx
      jz @@skipcos
      vmovupd [rdx + rax], zmm9
      @@skipcos:
      test rcx, rcx
      jz @@skipsin
      vmovupd [rcx + rax], zmm8
      @@skipsin:
      add rax, 64;
      cmp rax, r10;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVX512MatrixExpm1Row(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = Dest, rdx = Src, r8 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm0, [rdx + rax]          // x
      vmovapd zmm1, zmm0
      vbroadcastsd zmm15, [rip + cDExpUnder]
      vmaxpd zmm1, zmm1, zmm15
      vbroadcastsd zmm15, [rip + cDExpOver]
      vminpd zmm1, zmm1, zmm15           // xc

      vbroadcastsd zmm2, [rip + cDInvLn2]
      vmulpd zmm2, zmm1, zmm2
      vbroadcastsd zmm3, [rip + cDExpMagic]
      vaddpd zmm2, zmm2, zmm3
      vsubpd zmm4, zmm2, zmm3            // n

      vbroadcastsd zmm5, [rip + cDExpLn2Hi]
      vmulpd zmm5, zmm4, zmm5
      vsubpd zmm1, zmm1, zmm5
      vbroadcastsd zmm5, [rip + cDExpLn2Lo]
      vmulpd zmm5, zmm4, zmm5
      vsubpd zmm1, zmm1, zmm5            // r

      vbroadcastsd zmm2, [rip + cDExpC12]
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC11]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC10]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC9]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC8]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC7]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC6]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC5]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC4]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC3]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC2]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC1]
      vaddpd zmm2, zmm2, zmm5
      vmulpd zmm2, zmm2, zmm1
      vbroadcastsd zmm5, [rip + cDExpC0]
      vaddpd zmm2, zmm2, zmm5
      vscalefpd zmm6, zmm2, zmm4         // exp(x)

      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm9, zmm6, zmm15           // exp(x) - 1

      // small-range series: x * (C1 + C2 x + ... + C12 x^11)
      vmovapd zmm8, zmm0
      vbroadcastsd zmm15, [rip + cDNegQuarter]
      vmaxpd zmm8, zmm8, zmm15
      vbroadcastsd zmm15, [rip + cDQuarter]
      vminpd zmm8, zmm8, zmm15           // x clamped to [-0.25, 0.25]
      vbroadcastsd zmm7, [rip + cDExpC12]
      vbroadcastsd zmm15, [rip + cDExpC11]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC10]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC9]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC8]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC7]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC6]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC5]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC4]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC3]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC2]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vbroadcastsd zmm15, [rip + cDExpC1]
      vmulpd zmm7, zmm7, zmm8
      vaddpd zmm7, zmm7, zmm15
      vmulpd zmm7, zmm7, zmm8            // series

      vmovupd zmm15, [rip + cDAbsMask8]
      vandpd zmm10, zmm0, zmm15          // |x|
      vbroadcastsd zmm15, [rip + cDQuarter]
      vcmppd k1, zmm10, zmm15, 1         // |x| < 0.25
      vmovapd zmm9{k1}, zmm7

      vbroadcastsd zmm15, [rip + cDExpOver]
      vcmppd k2, zmm0, zmm15, 14
      vmovupd zmm15, [rip + cDPosInf8]
      vmovapd zmm9{k2}, zmm15

      vbroadcastsd zmm15, [rip + cDExpUnder]
      vcmppd k2, zmm0, zmm15, 1
      vbroadcastsd zmm15, [rip + cMinusOne]
      vmovapd zmm9{k2}, zmm15

      vcmppd k3, zmm0, zmm0, 3
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm9{k3}, zmm15

      vmovupd [rcx + rax], zmm9
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVX512MatrixLog1pRow(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = Dest, rdx = Src, r8 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm11, [rdx + rax]         // original x
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm0, zmm11, zmm15          // u = 1 + x
      vsubpd zmm13, zmm15, zmm0          // 1 - u
      vaddpd zmm13, zmm13, zmm11         // c = (1-u) + x

      vmovupd zmm1, [rip + cDAbsMask8]
      vandpd zmm1, zmm0, zmm1            // y = |x|

      vbroadcastsd zmm15, [rip + cDLogMinNorm]
      vcmppd k1, zmm1, zmm15, 1          // subnormal
      vbroadcastsd zmm15, [rip + cDLogSubScale]
      vmulpd zmm4, zmm1, zmm15
      vmovapd zmm1{k1}, zmm4             // scaled y

      vpsrlq zmm2, zmm1, 52
      vpandq zmm2, zmm2, [rip + cDExpMask8]
      vpsubq zmm2, zmm2, [rip + cDInt1023_8]
      vpaddq zmm2, zmm2, [rip + cDExpMagicBits8]
      vbroadcastsd zmm15, [rip + cDExpMagic]
      vsubpd zmm2, zmm2, zmm15           // e as double
      vbroadcastsd zmm15, [rip + cDFiftyFour]
      vsubpd zmm4, zmm2, zmm15
      vmovapd zmm2{k1}, zmm4             // e -= 54 for scaled subnormal

      vpandq zmm3, zmm1, [rip + cDInvMant8]
      vporq zmm3, zmm3, [rip + cDExpMant8]  // m in [1,2)

      vbroadcastsd zmm15, [rip + cDLogSqrt2]
      vcmppd k2, zmm3, zmm15, 14         // m > sqrt2
      vbroadcastsd zmm15, [rip + cDHalf]
      vmulpd zmm4, zmm3, zmm15
      vmovapd zmm3{k2}, zmm4             // m /= 2
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm4, zmm2, zmm15
      vmovapd zmm2{k2}, zmm4             // e += 1

      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm4, zmm3, zmm15           // m - 1
      vaddpd zmm5, zmm3, zmm15           // m + 1
      vdivpd zmm4, zmm4, zmm5            // z = (m-1)/(m+1)
      vmulpd zmm5, zmm4, zmm4            // z^2

      vbroadcastsd zmm6, [rip + cDLogC9]
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC8]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC7]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC6]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC5]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC4]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC3]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC2]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC1]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC0]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm4            // z * poly
      vaddpd zmm6, zmm6, zmm6            // 2*z*poly

      vbroadcastsd zmm15, [rip + cDLogLn2Hi]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7
      vbroadcastsd zmm15, [rip + cDLogLn2Lo]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7


      vdivpd zmm7, zmm13, zmm0           // c/u
      vaddpd zmm6, zmm6, zmm7            // log(u) + c/u

      vxorpd zmm15, zmm15, zmm15
      vcmppd k1, zmm11, zmm15, 0         // x == 0 (also -0)
      vmovapd zmm6{k1}, zmm11            // preserve signed zero
      vmovupd zmm15, [rip + cDPosInf8]
      vcmppd k2, zmm11, zmm15, 0         // x == +Inf
      vmovapd zmm6{k2}, zmm15
      vbroadcastsd zmm15, [rip + cMinusOne]
      vcmppd k3, zmm11, zmm15, 1         // x < -1
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm6{k3}, zmm15
      vbroadcastsd zmm15, [rip + cMinusOne]
      vcmppd k3, zmm11, zmm15, 0         // x == -1
      vmovupd zmm15, [rip + cDNegInf8]
      vmovapd zmm6{k3}, zmm15
      vcmppd k4, zmm11, zmm11, 3         // NaN
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm6{k4}, zmm15

      vmovupd [rcx + rax], zmm6
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVX512MatrixAtanhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = Dest, rdx = Src, r8 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm10, [rdx + rax]         // original x
      vmovupd zmm15, [rip + cDSignMask8]
      vandpd zmm11, zmm10, zmm15         // sign(x)
      vandpd zmm12, zmm10, [rip + cDAbsMask8]  // ax

      // t = 2*ax / (1-ax)
      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm13, zmm15, zmm12
      vbroadcastsd zmm15, [rip + cDTwo]
      vmulpd zmm14, zmm12, zmm15
      vdivpd zmm0, zmm14, zmm13          // t

      // log1p(t): u = 1+t, c = (1-u)+t
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm1, zmm0, zmm15
      vsubpd zmm13, zmm15, zmm1
      vaddpd zmm13, zmm13, zmm0
      vmovapd zmm0, zmm1                 // u

      vmovupd zmm1, [rip + cDAbsMask8]
      vandpd zmm1, zmm0, zmm1            // y = |x|

      vbroadcastsd zmm15, [rip + cDLogMinNorm]
      vcmppd k1, zmm1, zmm15, 1          // subnormal
      vbroadcastsd zmm15, [rip + cDLogSubScale]
      vmulpd zmm4, zmm1, zmm15
      vmovapd zmm1{k1}, zmm4             // scaled y

      vpsrlq zmm2, zmm1, 52
      vpandq zmm2, zmm2, [rip + cDExpMask8]
      vpsubq zmm2, zmm2, [rip + cDInt1023_8]
      vpaddq zmm2, zmm2, [rip + cDExpMagicBits8]
      vbroadcastsd zmm15, [rip + cDExpMagic]
      vsubpd zmm2, zmm2, zmm15           // e as double
      vbroadcastsd zmm15, [rip + cDFiftyFour]
      vsubpd zmm4, zmm2, zmm15
      vmovapd zmm2{k1}, zmm4             // e -= 54 for scaled subnormal

      vpandq zmm3, zmm1, [rip + cDInvMant8]
      vporq zmm3, zmm3, [rip + cDExpMant8]  // m in [1,2)

      vbroadcastsd zmm15, [rip + cDLogSqrt2]
      vcmppd k2, zmm3, zmm15, 14         // m > sqrt2
      vbroadcastsd zmm15, [rip + cDHalf]
      vmulpd zmm4, zmm3, zmm15
      vmovapd zmm3{k2}, zmm4             // m /= 2
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm4, zmm2, zmm15
      vmovapd zmm2{k2}, zmm4             // e += 1

      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm4, zmm3, zmm15           // m - 1
      vaddpd zmm5, zmm3, zmm15           // m + 1
      vdivpd zmm4, zmm4, zmm5            // z = (m-1)/(m+1)
      vmulpd zmm5, zmm4, zmm4            // z^2

      vbroadcastsd zmm6, [rip + cDLogC9]
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC8]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC7]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC6]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC5]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC4]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC3]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC2]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC1]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC0]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm4            // z * poly
      vaddpd zmm6, zmm6, zmm6            // 2*z*poly

      vbroadcastsd zmm15, [rip + cDLogLn2Hi]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7
      vbroadcastsd zmm15, [rip + cDLogLn2Lo]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7


      vdivpd zmm7, zmm13, zmm0
      vaddpd zmm6, zmm6, zmm7
      vbroadcastsd zmm15, [rip + cDHalf]
      vmulpd zmm6, zmm6, zmm15           // atanh(|x|)

      vbroadcastsd zmm15, [rip + cDOne]
      vcmppd k1, zmm12, zmm15, 0         // |x| == 1
      vmovupd zmm15, [rip + cDPosInf8]
      vmovapd zmm6{k1}, zmm15
      vbroadcastsd zmm15, [rip + cDOne]
      vcmppd k2, zmm12, zmm15, 14        // |x| > 1
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm6{k2}, zmm15
      vcmppd k3, zmm10, zmm10, 3         // NaN
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm6{k3}, zmm15

      vorpd zmm6, zmm6, zmm11            // sign(x)
      vmovupd [rcx + rax], zmm6
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVX512MatrixAsinhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = Dest, rdx = Src, r8 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm10, [rdx + rax]         // original x
      vmovupd zmm15, [rip + cDSignMask8]
      vandpd zmm11, zmm10, zmm15         // sign(x)
      vandpd zmm8, zmm10, [rip + cDAbsMask8]  // ax

      // small/normal branch: t = ax + ax^2/(1+sqrt(1+ax^2))
      vmulpd zmm1, zmm8, zmm8            // ax^2
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm2, zmm1, zmm15
      vsqrtpd zmm2, zmm2                 // s
      vaddpd zmm3, zmm2, zmm15           // 1+s
      vdivpd zmm4, zmm1, zmm3            // q
      vaddpd zmm5, zmm8, zmm4            // t
      vaddpd zmm0, zmm5, zmm15           // u = 1+t
      vsubpd zmm12, zmm15, zmm0
      vaddpd zmm12, zmm12, zmm5          // c = (1-u)+t
      vdivpd zmm9, zmm12, zmm0           // c/u

      vbroadcastsd zmm15, [rip + cDAsinhLarge]
      vcmppd k3, zmm8, zmm15, 14         // ax > 1e150
      vmovapd zmm0{k3}, zmm8             // log input: ax for large range

      vmovupd zmm1, [rip + cDAbsMask8]
      vandpd zmm1, zmm0, zmm1            // y = |x|

      vbroadcastsd zmm15, [rip + cDLogMinNorm]
      vcmppd k1, zmm1, zmm15, 1          // subnormal
      vbroadcastsd zmm15, [rip + cDLogSubScale]
      vmulpd zmm4, zmm1, zmm15
      vmovapd zmm1{k1}, zmm4             // scaled y

      vpsrlq zmm2, zmm1, 52
      vpandq zmm2, zmm2, [rip + cDExpMask8]
      vpsubq zmm2, zmm2, [rip + cDInt1023_8]
      vpaddq zmm2, zmm2, [rip + cDExpMagicBits8]
      vbroadcastsd zmm15, [rip + cDExpMagic]
      vsubpd zmm2, zmm2, zmm15           // e as double
      vbroadcastsd zmm15, [rip + cDFiftyFour]
      vsubpd zmm4, zmm2, zmm15
      vmovapd zmm2{k1}, zmm4             // e -= 54 for scaled subnormal

      vpandq zmm3, zmm1, [rip + cDInvMant8]
      vporq zmm3, zmm3, [rip + cDExpMant8]  // m in [1,2)

      vbroadcastsd zmm15, [rip + cDLogSqrt2]
      vcmppd k2, zmm3, zmm15, 14         // m > sqrt2
      vbroadcastsd zmm15, [rip + cDHalf]
      vmulpd zmm4, zmm3, zmm15
      vmovapd zmm3{k2}, zmm4             // m /= 2
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm4, zmm2, zmm15
      vmovapd zmm2{k2}, zmm4             // e += 1

      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm4, zmm3, zmm15           // m - 1
      vaddpd zmm5, zmm3, zmm15           // m + 1
      vdivpd zmm4, zmm4, zmm5            // z = (m-1)/(m+1)
      vmulpd zmm5, zmm4, zmm4            // z^2

      vbroadcastsd zmm6, [rip + cDLogC9]
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC8]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC7]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC6]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC5]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC4]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC3]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC2]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC1]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC0]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm4            // z * poly
      vaddpd zmm6, zmm6, zmm6            // 2*z*poly

      vbroadcastsd zmm15, [rip + cDLogLn2Hi]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7
      vbroadcastsd zmm15, [rip + cDLogLn2Lo]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7


      // small result = log(u) + c/u; large result = log(ax) + ln2
      vbroadcastsd zmm15, [rip + cDLn2]
      vaddpd zmm7, zmm6, zmm15
      vaddpd zmm6, zmm6, zmm9
      vmovapd zmm6{k3}, zmm7

      vmovupd zmm15, [rip + cDPosInf8]
      vcmppd k4, zmm8, zmm15, 0          // ax == Inf
      vmovapd zmm6{k4}, zmm15
      vcmppd k5, zmm10, zmm10, 3         // NaN
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm6{k5}, zmm15

      vorpd zmm6, zmm6, zmm11            // sign(x)
      vmovupd [rcx + rax], zmm6
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVX512MatrixAcoshRow(Dest, Src : PDouble; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}
   // rcx = Dest, rdx = Src, r8 = width

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov r9, r8;
   shl r9, 3;
   test r9, r9;
   jle @@done;

   xor rax, rax;
   @@loop:
      vmovupd zmm10, [rdx + rax]         // original x

      // small/normal branch: t = x-1; v = t + sqrt(t*(t+2))
      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm1, zmm10, zmm15          // t
      vbroadcastsd zmm15, [rip + cDTwo]
      vaddpd zmm2, zmm1, zmm15           // t + 2
      vmulpd zmm3, zmm1, zmm2
      vsqrtpd zmm4, zmm3
      vaddpd zmm5, zmm1, zmm4            // v
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm0, zmm5, zmm15           // u = 1+v
      vsubpd zmm12, zmm15, zmm0
      vaddpd zmm12, zmm12, zmm5          // c = (1-u)+v
      vdivpd zmm9, zmm12, zmm0           // c/u

      vbroadcastsd zmm15, [rip + cDAsinhLarge]
      vcmppd k3, zmm10, zmm15, 14        // x > 1e150
      vmovapd zmm0{k3}, zmm10            // log input: x for large range

      vmovupd zmm1, [rip + cDAbsMask8]
      vandpd zmm1, zmm0, zmm1            // y = |x|

      vbroadcastsd zmm15, [rip + cDLogMinNorm]
      vcmppd k1, zmm1, zmm15, 1          // subnormal
      vbroadcastsd zmm15, [rip + cDLogSubScale]
      vmulpd zmm4, zmm1, zmm15
      vmovapd zmm1{k1}, zmm4             // scaled y

      vpsrlq zmm2, zmm1, 52
      vpandq zmm2, zmm2, [rip + cDExpMask8]
      vpsubq zmm2, zmm2, [rip + cDInt1023_8]
      vpaddq zmm2, zmm2, [rip + cDExpMagicBits8]
      vbroadcastsd zmm15, [rip + cDExpMagic]
      vsubpd zmm2, zmm2, zmm15           // e as double
      vbroadcastsd zmm15, [rip + cDFiftyFour]
      vsubpd zmm4, zmm2, zmm15
      vmovapd zmm2{k1}, zmm4             // e -= 54 for scaled subnormal

      vpandq zmm3, zmm1, [rip + cDInvMant8]
      vporq zmm3, zmm3, [rip + cDExpMant8]  // m in [1,2)

      vbroadcastsd zmm15, [rip + cDLogSqrt2]
      vcmppd k2, zmm3, zmm15, 14         // m > sqrt2
      vbroadcastsd zmm15, [rip + cDHalf]
      vmulpd zmm4, zmm3, zmm15
      vmovapd zmm3{k2}, zmm4             // m /= 2
      vbroadcastsd zmm15, [rip + cDOne]
      vaddpd zmm4, zmm2, zmm15
      vmovapd zmm2{k2}, zmm4             // e += 1

      vbroadcastsd zmm15, [rip + cDOne]
      vsubpd zmm4, zmm3, zmm15           // m - 1
      vaddpd zmm5, zmm3, zmm15           // m + 1
      vdivpd zmm4, zmm4, zmm5            // z = (m-1)/(m+1)
      vmulpd zmm5, zmm4, zmm4            // z^2

      vbroadcastsd zmm6, [rip + cDLogC9]
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC8]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC7]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC6]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC5]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC4]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC3]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC2]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC1]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm5
      vbroadcastsd zmm7, [rip + cDLogC0]
      vaddpd zmm6, zmm6, zmm7
      vmulpd zmm6, zmm6, zmm4            // z * poly
      vaddpd zmm6, zmm6, zmm6            // 2*z*poly

      vbroadcastsd zmm15, [rip + cDLogLn2Hi]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7
      vbroadcastsd zmm15, [rip + cDLogLn2Lo]
      vmulpd zmm7, zmm2, zmm15
      vaddpd zmm6, zmm6, zmm7


      vbroadcastsd zmm15, [rip + cDLn2]
      vaddpd zmm7, zmm6, zmm15
      vaddpd zmm6, zmm6, zmm9
      vmovapd zmm6{k3}, zmm7

      vmovupd zmm15, [rip + cDPosInf8]
      vcmppd k4, zmm10, zmm15, 0         // x == +Inf
      vmovapd zmm6{k4}, zmm15
      vbroadcastsd zmm15, [rip + cDOne]
      vcmppd k4, zmm10, zmm15, 1         // x < 1
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm6{k4}, zmm15
      vcmppd k5, zmm10, zmm10, 3         // NaN
      vmovupd zmm15, [rip + cDNan8]
      vmovapd zmm6{k5}, zmm15

      vmovupd [rcx + rax], zmm6
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


end.
