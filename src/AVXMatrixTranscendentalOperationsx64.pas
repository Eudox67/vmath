// ###################################################################
// #### This file is part of the vmath project - a 64-bit, double-
// #### precision (mode objfpc) fork of mrMath:
// ####   https://github.com/mikerabat/mrmath
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###################################################################
unit AVXMatrixTranscendentalOperationsx64;

// ############################################################
// #### Hand-written AVX2 (4 x double) transcendental kernels
// ############################################################
//
// The AVX2 twin of AVX512MatrixTranscendentalOperationsx64. Same math, same
// contracts: one contiguous row per call, Width a positive multiple of 4, no
// alignment precondition, unaligned loads/stores, Dest and Src may alias.
//
// Exp uses a two-step power-of-two scale (n split into n1 + n2, each scaled
// with an integer exponent bit pattern) instead of AVX-512's vscalefpd, so the
// intermediate powers stay inside the normal double range and subnormal
// results are produced correctly. Only AVX/AVX2 instructions are used, so the
// same kernels run on the itAVX and itFMA tiers.

interface

{$MODE OBJFPC}{$H+}

{$I 'vMath_CPU.inc'}

uses MatrixConst;

procedure AVXMatrixExpRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixLogRow(Dest, Src : PDouble; Width : NativeInt); assembler;
// SinDest / CosDest may be nil to request only the other output.
procedure AVXMatrixSinCosRow(SinDest, CosDest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixTanRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixTanhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixSinhCoshRow(SinhDest, CosDest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixExpm1Row(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixLog1pRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixAtanhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixAsinhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixAcoshRow(Dest, Src : PDouble; Width : NativeInt); assembler;
procedure AVXMatrixAtanRow(Dest, Src : PDouble; Width : NativeInt); assembler;
// atan2(Y, X); Dest may alias Y or X.
procedure AVXMatrixAtan2Row(Dest, Y, X : PDouble; Width : NativeInt); assembler;

implementation

procedure AVXMatrixExpRow(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm0, [rdx + rax]          // x
      vbroadcastsd ymm15, [rip + cDExpUnder]
      vmaxpd ymm1, ymm0, ymm15
      vbroadcastsd ymm15, [rip + cDExpOver]
      vminpd ymm1, ymm1, ymm15

      vbroadcastsd ymm2, [rip + cDInvLn2]
      vmulpd ymm2, ymm1, ymm2
      vbroadcastsd ymm3, [rip + cDExpMagic]
      vaddpd ymm2, ymm2, ymm3
      vsubpd ymm4, ymm2, ymm3            // n as double

      vbroadcastsd ymm5, [rip + cDExpLn2Hi]
      vmulpd ymm5, ymm4, ymm5
      vsubpd ymm1, ymm1, ymm5
      vbroadcastsd ymm5, [rip + cDExpLn2Lo]
      vmulpd ymm5, ymm4, ymm5
      vsubpd ymm1, ymm1, ymm5            // r

      vbroadcastsd ymm2, [rip + cDExpC12]
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC11]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC10]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC9]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC8]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC7]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC6]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC5]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC4]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC3]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC2]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC1]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC0]
      vaddpd ymm2, ymm2, ymm5

      // n1 = round(n/2), n2 = n - n1
      vbroadcastsd ymm5, [rip + cDHalf]
      vmulpd ymm6, ymm4, ymm5
      vbroadcastsd ymm5, [rip + cDExpMagic]
      vaddpd ymm6, ymm6, ymm5
      vsubpd ymm6, ymm6, ymm5
      vsubpd ymm7, ymm4, ymm6

      // scale by 2^n1 and 2^n2 through exponent bit patterns
      vcvttpd2dq xmm8, ymm6
      vpmovsxdq ymm8, xmm8
      vpaddq ymm8, ymm8, [rip + cDInt1023_8]
      vpsllq ymm8, ymm8, 52
      vmulpd ymm2, ymm2, ymm8

      vcvttpd2dq xmm9, ymm7
      vpmovsxdq ymm9, xmm9
      vpaddq ymm9, ymm9, [rip + cDInt1023_8]
      vpsllq ymm9, ymm9, 52
      vmulpd ymm2, ymm2, ymm9

      // special values from original x (ymm0)
      vbroadcastsd ymm15, [rip + cDExpOver]
      vcmppd ymm13, ymm0, ymm15, 14      // over
      vbroadcastsd ymm15, [rip + cDExpUnder]
      vcmppd ymm14, ymm0, ymm15, 1       // under
      vcmppd ymm12, ymm0, ymm0, 3        // unordered
      vxorpd ymm9, ymm9, ymm9
      vblendvpd ymm2, ymm2, ymm9, ymm14
      vmovupd ymm15, [rip + cDPosInf8]
      vblendvpd ymm2, ymm2, ymm15, ymm13
      vaddpd ymm0, ymm0, ymm0
      vblendvpd ymm2, ymm2, ymm0, ymm12

      vmovupd [rcx + rax], ymm2
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixLogRow(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm0, [rdx + rax]          // original x
      vmovupd ymm1, [rip + cDAbsMask8]
      vandpd ymm1, ymm0, ymm1            // y = |x|

      vbroadcastsd ymm15, [rip + cDLogMinNorm]
      vcmppd ymm13, ymm1, ymm15, 1       // subnormal
      vbroadcastsd ymm15, [rip + cDLogSubScale]
      vmulpd ymm4, ymm1, ymm15
      vblendvpd ymm1, ymm1, ymm4, ymm13

      vpsrlq ymm2, ymm1, 52
      vpand ymm2, ymm2, [rip + cDExpMask8]
      vpsubq ymm2, ymm2, [rip + cDInt1023_8]
      vpaddq ymm2, ymm2, [rip + cDExpMagicBits8]
      vbroadcastsd ymm15, [rip + cDExpMagic]
      vsubpd ymm2, ymm2, ymm15           // e as double
      vbroadcastsd ymm15, [rip + cDFiftyFour]
      vsubpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm13  // e -= 54 for subnormal

      vpand ymm3, ymm1, [rip + cDInvMant8]
      vpor ymm3, ymm3, [rip + cDExpMant8]

      vbroadcastsd ymm15, [rip + cDLogSqrt2]
      vcmppd ymm14, ymm3, ymm15, 14      // m > sqrt2
      vbroadcastsd ymm15, [rip + cDHalf]
      vmulpd ymm4, ymm3, ymm15
      vblendvpd ymm3, ymm3, ymm4, ymm14
      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm14

      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm4, ymm3, ymm15
      vaddpd ymm5, ymm3, ymm15
      vdivpd ymm4, ymm4, ymm5            // z
      vmulpd ymm5, ymm4, ymm4            // z^2

      vbroadcastsd ymm6, [rip + cDLogC9]
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC8]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC7]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC6]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC5]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC4]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC3]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC2]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC1]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC0]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm4
      vaddpd ymm6, ymm6, ymm6

      vbroadcastsd ymm15, [rip + cDLogLn2Hi]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7
      vbroadcastsd ymm15, [rip + cDLogLn2Lo]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7

      // special values
      vxorpd ymm15, ymm15, ymm15
      vcmppd ymm8, ymm0, ymm15, 0        // zero
      vcmppd ymm9, ymm0, ymm15, 1        // negative
      vcmppd ymm10, ymm0, ymm0, 3        // NaN
      vmovupd ymm11, [rip + cDPosInf8]
      vcmppd ymm11, ymm0, ymm11, 0       // +Inf
      vmovupd ymm15, [rip + cDNegInf8]
      vblendvpd ymm6, ymm6, ymm15, ymm8
      vmovupd ymm15, [rip + cDPosInf8]
      vblendvpd ymm6, ymm6, ymm15, ymm11
      vaddpd ymm0, ymm0, ymm0
      vblendvpd ymm6, ymm6, ymm0, ymm10
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm6, ymm6, ymm15, ymm9

      vmovupd [rcx + rax], ymm6
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixSinCosRow(SinDest, CosDest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm0, [r8 + rax]           // x

      vbroadcastsd ymm2, [rip + cDTwoOverPi]
      vmulpd ymm2, ymm0, ymm2
      vbroadcastsd ymm3, [rip + cDExpMagic]
      vaddpd ymm2, ymm2, ymm3
      vsubpd ymm2, ymm2, ymm3            // q as double
      vcvttpd2dq xmm8, ymm2              // q as int32

      vbroadcastsd ymm5, [rip + cDPi2P0]
      vmulpd ymm5, ymm2, ymm5
      vsubpd ymm1, ymm0, ymm5
      vbroadcastsd ymm5, [rip + cDPi2P1]
      vmulpd ymm5, ymm2, ymm5
      vsubpd ymm1, ymm1, ymm5
      vbroadcastsd ymm5, [rip + cDPi2P2]
      vmulpd ymm5, ymm2, ymm5
      vsubpd ymm1, ymm1, ymm5
      vbroadcastsd ymm5, [rip + cDPi2P3]
      vmulpd ymm5, ymm2, ymm5
      vsubpd ymm1, ymm1, ymm5            // r

      vmulpd ymm3, ymm1, ymm1            // r^2

      vbroadcastsd ymm6, [rip + cDSinC7]
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC6]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC5]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC4]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC3]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC2]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC1]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC0]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm1            // sin(r)

      vbroadcastsd ymm7, [rip + cDCosC8]
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC7]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC6]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC5]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC4]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC3]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC2]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC1]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC0]
      vaddpd ymm7, ymm7, ymm5            // cos(r)

      // quadrant masks from q & 3
      vpand xmm8, xmm8, [rip + cDInt3_8]
      vpand xmm9, xmm8, [rip + cDInt1_8]
      vpcmpeqd xmm9, xmm9, [rip + cDInt1_8]
      vpand xmm10, xmm8, [rip + cDInt2_8]
      vpcmpeqd xmm10, xmm10, [rip + cDInt2_8]
      vpmovsxdq ymm12, xmm9              // bit 0 mask (qword lanes)
      vpmovsxdq ymm13, xmm10             // bit 1 mask

      vblendvpd ymm2, ymm6, ymm7, ymm12  // sin base
      vblendvpd ymm4, ymm7, ymm6, ymm12  // cos base
      vmovupd ymm11, [rip + cDSignMask8]
      vandpd ymm5, ymm13, ymm11
      vxorpd ymm2, ymm2, ymm5            // sin sign flips with bit1
      vpxor ymm5, ymm12, ymm13
      vandpd ymm5, ymm5, ymm11
      vxorpd ymm4, ymm4, ymm5            // cos sign flips with bit1 xor bit0

      test rdx, rdx
      jz @@skipcos
      vmovupd [rdx + rax], ymm4
      @@skipcos:
      test rcx, rcx
      jz @@skipsin
      vmovupd [rcx + rax], ymm2
      @@skipsin:
      add rax, 32;
      cmp rax, r10;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixAtanRow(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm0, [rdx + rax]          // x
      vmovupd ymm9, [rip + cDSignMask8]
      vandpd ymm2, ymm0, ymm9            // sign bits
      vmovupd ymm1, [rip + cDAbsMask8]
      vandpd ymm1, ymm0, ymm1            // a = |x|

      vbroadcastsd ymm15, [rip + cDOne]
      vcmppd ymm12, ymm1, ymm15, 14      // a > 1
      vdivpd ymm3, ymm15, ymm1
      vblendvpd ymm1, ymm1, ymm3, ymm12  // u

      vbroadcastsd ymm15, [rip + cDTanPi8]
      vcmppd ymm13, ymm1, ymm15, 14      // u > tan(pi/8)

      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm4, ymm1, ymm15
      vaddpd ymm5, ymm1, ymm15
      vdivpd ymm4, ymm4, ymm5
      vblendvpd ymm1, ymm1, ymm4, ymm13  // v

      vmulpd ymm5, ymm1, ymm1            // z = v^2

      vbroadcastsd ymm6, [rip + cDAtanC19]
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC18]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC17]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC16]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC15]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC14]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC13]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC12]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC11]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC10]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC9]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC8]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC7]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC6]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC5]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC4]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC3]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC2]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC1]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC0]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm1

      vbroadcastsd ymm15, [rip + cDPiOver4]
      vaddpd ymm3, ymm6, ymm15
      vblendvpd ymm6, ymm6, ymm3, ymm13
      vbroadcastsd ymm15, [rip + cDPiOver2]
      vsubpd ymm3, ymm15, ymm6
      vblendvpd ymm6, ymm6, ymm3, ymm12

      vorpd ymm6, ymm6, ymm2
      vmovupd [rcx + rax], ymm6
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixAtan2Row(Dest, Y, X : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm0, [r8 + rax]           // x
      vmovupd ymm1, [rdx + rax]          // y
      vmovupd ymm14, [rip + cDSignMask8]
      vandpd ymm8, ymm0, ymm14           // sign(x)
      vandpd ymm9, ymm1, ymm14           // sign(y)
      vandpd ymm2, ymm0, [rip + cDAbsMask8]  // ax
      vandpd ymm3, ymm1, [rip + cDAbsMask8]  // ay

      vminpd ymm4, ymm2, ymm3
      vmaxpd ymm5, ymm2, ymm3
      vdivpd ymm4, ymm4, ymm5            // z = m/M

      // both infinite -> z = 1
      vmovupd ymm15, [rip + cDPosInf8]
      vcmppd ymm13, ymm2, ymm15, 0
      vcmppd ymm12, ymm3, ymm15, 0
      vandpd ymm13, ymm13, ymm12
      vbroadcastsd ymm15, [rip + cDOne]
      vblendvpd ymm4, ymm4, ymm15, ymm13

      // both zero
      vxorpd ymm15, ymm15, ymm15
      vcmppd ymm14, ymm5, ymm15, 0

      // atan(z), z in [0,1]
      vbroadcastsd ymm15, [rip + cDTanPi8]
      vcmppd ymm12, ymm4, ymm15, 14      // z > tan(pi/8)
      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm6, ymm4, ymm15
      vaddpd ymm7, ymm4, ymm15
      vdivpd ymm6, ymm6, ymm7
      vblendvpd ymm4, ymm4, ymm6, ymm12  // v
      vmulpd ymm5, ymm4, ymm4            // v^2

      vbroadcastsd ymm6, [rip + cDAtanC19]
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC18]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC17]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC16]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC15]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC14]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC13]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC12]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC11]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC10]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC9]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC8]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC7]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC6]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC5]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC4]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC3]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC2]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC1]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDAtanC0]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm4

      vbroadcastsd ymm15, [rip + cDPiOver4]
      vaddpd ymm7, ymm6, ymm15
      vblendvpd ymm6, ymm6, ymm7, ymm12

      vcmppd ymm12, ymm2, ymm3, 1        // ax < ay
      vbroadcastsd ymm15, [rip + cDPiOver2]
      vsubpd ymm7, ymm15, ymm6
      vblendvpd ymm6, ymm6, ymm7, ymm12

      vxorpd ymm15, ymm15, ymm15
      vcmppd ymm12, ymm0, ymm15, 1       // x < 0
      vbroadcastsd ymm15, [rip + cDPi]
      vsubpd ymm7, ymm15, ymm6
      vblendvpd ymm6, ymm6, ymm7, ymm12

      vorpd ymm6, ymm6, ymm9             // sign of y

      // both zero: xsignsign -> 0 > xsign (signed)
      vxorpd ymm15, ymm15, ymm15
      vpcmpgtq ymm12, ymm15, ymm8
      vbroadcastsd ymm15, [rip + cDPi]
      vxorpd ymm7, ymm7, ymm7
      vblendvpd ymm7, ymm7, ymm15, ymm12
      vorpd ymm7, ymm7, ymm9
      vblendvpd ymm6, ymm6, ymm7, ymm14

      // NaN propagation
      vcmppd ymm12, ymm0, ymm0, 3
      vcmppd ymm13, ymm1, ymm1, 3
      vorpd ymm12, ymm12, ymm13
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm6, ymm6, ymm15, ymm12

      vmovupd [rcx + rax], ymm6
      add rax, 32;
      cmp rax, r10;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;
procedure AVXMatrixTanRow(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm0, [rdx + rax]           // x

      vbroadcastsd ymm2, [rip + cDTwoOverPi]
      vmulpd ymm2, ymm0, ymm2
      vbroadcastsd ymm3, [rip + cDExpMagic]
      vaddpd ymm2, ymm2, ymm3
      vsubpd ymm2, ymm2, ymm3            // q as double
      vcvttpd2dq xmm8, ymm2              // q as int32

      vbroadcastsd ymm5, [rip + cDPi2P0]
      vmulpd ymm5, ymm2, ymm5
      vsubpd ymm1, ymm0, ymm5
      vbroadcastsd ymm5, [rip + cDPi2P1]
      vmulpd ymm5, ymm2, ymm5
      vsubpd ymm1, ymm1, ymm5
      vbroadcastsd ymm5, [rip + cDPi2P2]
      vmulpd ymm5, ymm2, ymm5
      vsubpd ymm1, ymm1, ymm5
      vbroadcastsd ymm5, [rip + cDPi2P3]
      vmulpd ymm5, ymm2, ymm5
      vsubpd ymm1, ymm1, ymm5            // r

      vmulpd ymm3, ymm1, ymm1            // r^2

      vbroadcastsd ymm6, [rip + cDSinC7]
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC6]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC5]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC4]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC3]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC2]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC1]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm3
      vbroadcastsd ymm5, [rip + cDSinC0]
      vaddpd ymm6, ymm6, ymm5
      vmulpd ymm6, ymm6, ymm1            // sin(r)

      vbroadcastsd ymm7, [rip + cDCosC8]
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC7]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC6]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC5]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC4]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC3]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC2]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC1]
      vaddpd ymm7, ymm7, ymm5
      vmulpd ymm7, ymm7, ymm3
      vbroadcastsd ymm5, [rip + cDCosC0]
      vaddpd ymm7, ymm7, ymm5            // cos(r)

      // quadrant masks from q & 3
      vpand xmm8, xmm8, [rip + cDInt3_8]
      vpand xmm9, xmm8, [rip + cDInt1_8]
      vpcmpeqd xmm9, xmm9, [rip + cDInt1_8]
      vpand xmm10, xmm8, [rip + cDInt2_8]
      vpcmpeqd xmm10, xmm10, [rip + cDInt2_8]
      vpmovsxdq ymm12, xmm9              // bit 0 mask (qword lanes)
      vpmovsxdq ymm13, xmm10             // bit 1 mask

      vblendvpd ymm2, ymm6, ymm7, ymm12  // sin base
      vblendvpd ymm4, ymm7, ymm6, ymm12  // cos base
      vmovupd ymm11, [rip + cDSignMask8]
      vandpd ymm5, ymm13, ymm11
      vxorpd ymm2, ymm2, ymm5            // sin sign flips with bit1
      vpxor ymm5, ymm12, ymm13
      vandpd ymm5, ymm5, ymm11
      vxorpd ymm4, ymm4, ymm5            // cos sign flips with bit1 xor bit0

      vdivpd ymm2, ymm2, ymm4
      vmovupd [rcx + rax], ymm2
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVXMatrixTanhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm0, [rdx + rax]          // x
      vmovupd ymm15, [rip + cDSignMask8]
      vandpd ymm11, ymm0, ymm15          // sign bits
      vandpd ymm10, ymm0, [rip + cDAbsMask8]  // ax

      vbroadcastsd ymm15, [rip + cDNegTwo]
      vmulpd ymm1, ymm10, ymm15
      vbroadcastsd ymm15, [rip + cDExpUnder]
      vmaxpd ymm1, ymm1, ymm15           // xc

      vbroadcastsd ymm2, [rip + cDInvLn2]
      vmulpd ymm2, ymm1, ymm2
      vbroadcastsd ymm3, [rip + cDExpMagic]
      vaddpd ymm2, ymm2, ymm3
      vsubpd ymm4, ymm2, ymm3            // n

      vbroadcastsd ymm5, [rip + cDExpLn2Hi]
      vmulpd ymm5, ymm4, ymm5
      vsubpd ymm1, ymm1, ymm5
      vbroadcastsd ymm5, [rip + cDExpLn2Lo]
      vmulpd ymm5, ymm4, ymm5
      vsubpd ymm1, ymm1, ymm5            // r

      vbroadcastsd ymm2, [rip + cDExpC12]
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC11]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC10]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC9]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC8]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC7]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC6]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC5]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC4]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC3]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC2]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC1]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC0]
      vaddpd ymm2, ymm2, ymm5

      // split 2^n scaling (n1 + n2)
      vbroadcastsd ymm5, [rip + cDHalf]
      vmulpd ymm6, ymm4, ymm5
      vbroadcastsd ymm5, [rip + cDExpMagic]
      vaddpd ymm6, ymm6, ymm5
      vsubpd ymm6, ymm6, ymm5
      vsubpd ymm7, ymm4, ymm6

      vcvttpd2dq xmm8, ymm6
      vpmovsxdq ymm8, xmm8
      vpaddq ymm8, ymm8, [rip + cDInt1023_8]
      vpsllq ymm8, ymm8, 52
      vmulpd ymm2, ymm2, ymm8

      vcvttpd2dq xmm9, ymm7
      vpmovsxdq ymm9, xmm9
      vpaddq ymm9, ymm9, [rip + cDInt1023_8]
      vpsllq ymm9, ymm9, 52
      vmulpd ymm6, ymm2, ymm9            // e

      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm7, ymm6, ymm15
      vaddpd ymm8, ymm6, ymm6
      vdivpd ymm8, ymm8, ymm7
      vsubpd ymm9, ymm15, ymm8

      vbroadcastsd ymm15, [rip + cDQuarter]
      vminpd ymm14, ymm10, ymm15
      vmulpd ymm12, ymm14, ymm14
      vbroadcastsd ymm13, [rip + cDTanhC19]
      vbroadcastsd ymm15, [rip + cDTanhC17]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDTanhC15]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDTanhC13]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDTanhC11]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDTanhC9]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDTanhC7]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDTanhC5]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDTanhC3]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDTanhC1]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vmulpd ymm13, ymm13, ymm14

      vbroadcastsd ymm15, [rip + cDQuarter]
      vcmppd ymm8, ymm10, ymm15, 1
      vblendvpd ymm9, ymm9, ymm13, ymm8
      vorpd ymm9, ymm9, ymm11

      vcmppd ymm8, ymm0, ymm0, 3
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm9, ymm9, ymm15, ymm8

      vmovupd [rcx + rax], ymm9
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVXMatrixSinhCoshRow(SinhDest, CosDest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm0, [r8 + rax]           // x
      vmovupd ymm15, [rip + cDSignMask8]
      vandpd ymm11, ymm0, ymm15          // sign(x)
      vandpd ymm10, ymm0, [rip + cDAbsMask8]  // ax

      vbroadcastsd ymm15, [rip + cDExpOver]
      vminpd ymm1, ymm10, ymm15          // xc

      vbroadcastsd ymm2, [rip + cDInvLn2]
      vmulpd ymm2, ymm1, ymm2
      vbroadcastsd ymm3, [rip + cDExpMagic]
      vaddpd ymm2, ymm2, ymm3
      vsubpd ymm4, ymm2, ymm3            // n

      vbroadcastsd ymm5, [rip + cDExpLn2Hi]
      vmulpd ymm5, ymm4, ymm5
      vsubpd ymm1, ymm1, ymm5
      vbroadcastsd ymm5, [rip + cDExpLn2Lo]
      vmulpd ymm5, ymm4, ymm5
      vsubpd ymm1, ymm1, ymm5            // r

      vbroadcastsd ymm2, [rip + cDExpC12]
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC11]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC10]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC9]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC8]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC7]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC6]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC5]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC4]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC3]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC2]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC1]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC0]
      vaddpd ymm2, ymm2, ymm5

      vbroadcastsd ymm5, [rip + cDHalf]
      vmulpd ymm6, ymm4, ymm5
      vbroadcastsd ymm5, [rip + cDExpMagic]
      vaddpd ymm6, ymm6, ymm5
      vsubpd ymm6, ymm6, ymm5
      vsubpd ymm7, ymm4, ymm6

      vcvttpd2dq xmm8, ymm6
      vpmovsxdq ymm8, xmm8
      vpaddq ymm8, ymm8, [rip + cDInt1023_8]
      vpsllq ymm8, ymm8, 52
      vmulpd ymm2, ymm2, ymm8

      vcvttpd2dq xmm9, ymm7
      vpmovsxdq ymm9, xmm9
      vpaddq ymm9, ymm9, [rip + cDInt1023_8]
      vpsllq ymm9, ymm9, 52
      vmulpd ymm6, ymm2, ymm9            // e

      vbroadcastsd ymm15, [rip + cDOne]
      vdivpd ymm7, ymm15, ymm6           // 1/e
      vbroadcastsd ymm15, [rip + cDHalf]
      vsubpd ymm8, ymm6, ymm7
      vmulpd ymm8, ymm8, ymm15           // sinh normal
      vaddpd ymm9, ymm6, ymm7
      vmulpd ymm9, ymm9, ymm15           // cosh normal

      vbroadcastsd ymm15, [rip + cDHalf]
      vminpd ymm14, ymm10, ymm15         // axs
      vmulpd ymm12, ymm14, ymm14         // z

      vbroadcastsd ymm13, [rip + cDSinhC13]
      vbroadcastsd ymm15, [rip + cDSinhC11]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDSinhC9]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDSinhC7]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDSinhC5]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDSinhC3]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vbroadcastsd ymm15, [rip + cDSinhC1]
      vmulpd ymm13, ymm13, ymm12
      vaddpd ymm13, ymm13, ymm15
      vmulpd ymm13, ymm13, ymm14         // sinh series

      vbroadcastsd ymm7, [rip + cDCoshC14]
      vbroadcastsd ymm15, [rip + cDCoshC12]
      vmulpd ymm7, ymm7, ymm12
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDCoshC10]
      vmulpd ymm7, ymm7, ymm12
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDCoshC8]
      vmulpd ymm7, ymm7, ymm12
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDCoshC6]
      vmulpd ymm7, ymm7, ymm12
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDCoshC4]
      vmulpd ymm7, ymm7, ymm12
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDCoshC2]
      vmulpd ymm7, ymm7, ymm12
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDCoshC0]
      vmulpd ymm7, ymm7, ymm12
      vaddpd ymm7, ymm7, ymm15           // cosh series

      vbroadcastsd ymm15, [rip + cDHalf]
      vcmppd ymm5, ymm10, ymm15, 1
      vblendvpd ymm8, ymm8, ymm13, ymm5
      vblendvpd ymm9, ymm9, ymm7, ymm5

      vbroadcastsd ymm15, [rip + cDExpOver]
      vcmppd ymm3, ymm10, ymm15, 14
      vmovupd ymm15, [rip + cDPosInf8]
      vblendvpd ymm8, ymm8, ymm15, ymm3
      vblendvpd ymm9, ymm9, ymm15, ymm3

      vorpd ymm8, ymm8, ymm11

      vcmppd ymm2, ymm0, ymm0, 3
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm8, ymm8, ymm15, ymm2
      vblendvpd ymm9, ymm9, ymm15, ymm2

      test rdx, rdx
      jz @@skipcos
      vmovupd [rdx + rax], ymm9
      @@skipcos:
      test rcx, rcx
      jz @@skipsin
      vmovupd [rcx + rax], ymm8
      @@skipsin:
      add rax, 32;
      cmp rax, r10;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVXMatrixExpm1Row(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm0, [rdx + rax]          // x
      vmovapd ymm1, ymm0
      vbroadcastsd ymm15, [rip + cDExpUnder]
      vmaxpd ymm1, ymm1, ymm15
      vbroadcastsd ymm15, [rip + cDExpOver]
      vminpd ymm1, ymm1, ymm15           // xc

      vbroadcastsd ymm2, [rip + cDInvLn2]
      vmulpd ymm2, ymm1, ymm2
      vbroadcastsd ymm3, [rip + cDExpMagic]
      vaddpd ymm2, ymm2, ymm3
      vsubpd ymm4, ymm2, ymm3            // n

      vbroadcastsd ymm5, [rip + cDExpLn2Hi]
      vmulpd ymm5, ymm4, ymm5
      vsubpd ymm1, ymm1, ymm5
      vbroadcastsd ymm5, [rip + cDExpLn2Lo]
      vmulpd ymm5, ymm4, ymm5
      vsubpd ymm1, ymm1, ymm5            // r

      vbroadcastsd ymm2, [rip + cDExpC12]
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC11]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC10]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC9]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC8]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC7]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC6]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC5]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC4]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC3]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC2]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC1]
      vaddpd ymm2, ymm2, ymm5
      vmulpd ymm2, ymm2, ymm1
      vbroadcastsd ymm5, [rip + cDExpC0]
      vaddpd ymm2, ymm2, ymm5

      vbroadcastsd ymm5, [rip + cDHalf]
      vmulpd ymm6, ymm4, ymm5
      vbroadcastsd ymm5, [rip + cDExpMagic]
      vaddpd ymm6, ymm6, ymm5
      vsubpd ymm6, ymm6, ymm5
      vsubpd ymm7, ymm4, ymm6

      vcvttpd2dq xmm8, ymm6
      vpmovsxdq ymm8, xmm8
      vpaddq ymm8, ymm8, [rip + cDInt1023_8]
      vpsllq ymm8, ymm8, 52
      vmulpd ymm2, ymm2, ymm8

      vcvttpd2dq xmm9, ymm7
      vpmovsxdq ymm9, xmm9
      vpaddq ymm9, ymm9, [rip + cDInt1023_8]
      vpsllq ymm9, ymm9, 52
      vmulpd ymm6, ymm2, ymm9            // exp(x)

      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm9, ymm6, ymm15           // exp(x) - 1

      vmovapd ymm8, ymm0
      vbroadcastsd ymm15, [rip + cDNegQuarter]
      vmaxpd ymm8, ymm8, ymm15
      vbroadcastsd ymm15, [rip + cDQuarter]
      vminpd ymm8, ymm8, ymm15           // x clamped to [-0.25, 0.25]
      vbroadcastsd ymm7, [rip + cDExpC12]
      vbroadcastsd ymm15, [rip + cDExpC11]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC10]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC9]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC8]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC7]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC6]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC5]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC4]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC3]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC2]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vbroadcastsd ymm15, [rip + cDExpC1]
      vmulpd ymm7, ymm7, ymm8
      vaddpd ymm7, ymm7, ymm15
      vmulpd ymm7, ymm7, ymm8

      vmovupd ymm15, [rip + cDAbsMask8]
      vandpd ymm10, ymm0, ymm15
      vbroadcastsd ymm15, [rip + cDQuarter]
      vcmppd ymm5, ymm10, ymm15, 1
      vblendvpd ymm9, ymm9, ymm7, ymm5

      vbroadcastsd ymm15, [rip + cDExpOver]
      vcmppd ymm3, ymm0, ymm15, 14
      vmovupd ymm15, [rip + cDPosInf8]
      vblendvpd ymm9, ymm9, ymm15, ymm3

      vbroadcastsd ymm15, [rip + cDExpUnder]
      vcmppd ymm3, ymm0, ymm15, 1
      vbroadcastsd ymm15, [rip + cMinusOne]
      vblendvpd ymm9, ymm9, ymm15, ymm3

      vcmppd ymm3, ymm0, ymm0, 3
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm9, ymm9, ymm15, ymm3

      vmovupd [rcx + rax], ymm9
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVXMatrixLog1pRow(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm11, [rdx + rax]         // original x
      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm0, ymm11, ymm15          // u = 1 + x
      vsubpd ymm12, ymm15, ymm0          // 1 - u
      vaddpd ymm12, ymm12, ymm11         // c = (1-u) + x

      vmovupd ymm1, [rip + cDAbsMask8]
      vandpd ymm1, ymm0, ymm1            // y = |x|

      vbroadcastsd ymm15, [rip + cDLogMinNorm]
      vcmppd ymm13, ymm1, ymm15, 1       // subnormal
      vbroadcastsd ymm15, [rip + cDLogSubScale]
      vmulpd ymm4, ymm1, ymm15
      vblendvpd ymm1, ymm1, ymm4, ymm13

      vpsrlq ymm2, ymm1, 52
      vpand ymm2, ymm2, [rip + cDExpMask8]
      vpsubq ymm2, ymm2, [rip + cDInt1023_8]
      vpaddq ymm2, ymm2, [rip + cDExpMagicBits8]
      vbroadcastsd ymm15, [rip + cDExpMagic]
      vsubpd ymm2, ymm2, ymm15           // e as double
      vbroadcastsd ymm15, [rip + cDFiftyFour]
      vsubpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm13  // e -= 54 for subnormal

      vpand ymm3, ymm1, [rip + cDInvMant8]
      vpor ymm3, ymm3, [rip + cDExpMant8]

      vbroadcastsd ymm15, [rip + cDLogSqrt2]
      vcmppd ymm14, ymm3, ymm15, 14      // m > sqrt2
      vbroadcastsd ymm15, [rip + cDHalf]
      vmulpd ymm4, ymm3, ymm15
      vblendvpd ymm3, ymm3, ymm4, ymm14
      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm14

      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm4, ymm3, ymm15
      vaddpd ymm5, ymm3, ymm15
      vdivpd ymm4, ymm4, ymm5            // z
      vmulpd ymm5, ymm4, ymm4            // z^2

      vbroadcastsd ymm6, [rip + cDLogC9]
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC8]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC7]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC6]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC5]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC4]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC3]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC2]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC1]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC0]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm4
      vaddpd ymm6, ymm6, ymm6

      vbroadcastsd ymm15, [rip + cDLogLn2Hi]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7
      vbroadcastsd ymm15, [rip + cDLogLn2Lo]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7


      vdivpd ymm7, ymm12, ymm0
      vaddpd ymm6, ymm6, ymm7

      vxorpd ymm15, ymm15, ymm15
      vcmppd ymm8, ymm11, ymm15, 0
      vblendvpd ymm6, ymm6, ymm11, ymm8
      vmovupd ymm15, [rip + cDPosInf8]
      vcmppd ymm8, ymm11, ymm15, 0
      vblendvpd ymm6, ymm6, ymm15, ymm8
      vbroadcastsd ymm15, [rip + cMinusOne]
      vcmppd ymm8, ymm11, ymm15, 1
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm6, ymm6, ymm15, ymm8
      vbroadcastsd ymm15, [rip + cMinusOne]
      vcmppd ymm8, ymm11, ymm15, 0
      vmovupd ymm15, [rip + cDNegInf8]
      vblendvpd ymm6, ymm6, ymm15, ymm8
      vcmppd ymm8, ymm11, ymm11, 3
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm6, ymm6, ymm15, ymm8

      vmovupd [rcx + rax], ymm6
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVXMatrixAtanhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm10, [rdx + rax]         // original x
      vmovupd ymm15, [rip + cDSignMask8]
      vandpd ymm11, ymm10, ymm15         // sign(x)
      vandpd ymm8, ymm10, [rip + cDAbsMask8]  // ax

      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm0, ymm15, ymm8
      vbroadcastsd ymm15, [rip + cDTwo]
      vmulpd ymm1, ymm8, ymm15
      vdivpd ymm0, ymm1, ymm0            // t

      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm2, ymm0, ymm15
      vsubpd ymm12, ymm15, ymm2
      vaddpd ymm12, ymm12, ymm0
      vmovapd ymm0, ymm2                 // u

      vmovupd ymm1, [rip + cDAbsMask8]
      vandpd ymm1, ymm0, ymm1            // y = |x|

      vbroadcastsd ymm15, [rip + cDLogMinNorm]
      vcmppd ymm13, ymm1, ymm15, 1       // subnormal
      vbroadcastsd ymm15, [rip + cDLogSubScale]
      vmulpd ymm4, ymm1, ymm15
      vblendvpd ymm1, ymm1, ymm4, ymm13

      vpsrlq ymm2, ymm1, 52
      vpand ymm2, ymm2, [rip + cDExpMask8]
      vpsubq ymm2, ymm2, [rip + cDInt1023_8]
      vpaddq ymm2, ymm2, [rip + cDExpMagicBits8]
      vbroadcastsd ymm15, [rip + cDExpMagic]
      vsubpd ymm2, ymm2, ymm15           // e as double
      vbroadcastsd ymm15, [rip + cDFiftyFour]
      vsubpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm13  // e -= 54 for subnormal

      vpand ymm3, ymm1, [rip + cDInvMant8]
      vpor ymm3, ymm3, [rip + cDExpMant8]

      vbroadcastsd ymm15, [rip + cDLogSqrt2]
      vcmppd ymm14, ymm3, ymm15, 14      // m > sqrt2
      vbroadcastsd ymm15, [rip + cDHalf]
      vmulpd ymm4, ymm3, ymm15
      vblendvpd ymm3, ymm3, ymm4, ymm14
      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm14

      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm4, ymm3, ymm15
      vaddpd ymm5, ymm3, ymm15
      vdivpd ymm4, ymm4, ymm5            // z
      vmulpd ymm5, ymm4, ymm4            // z^2

      vbroadcastsd ymm6, [rip + cDLogC9]
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC8]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC7]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC6]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC5]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC4]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC3]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC2]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC1]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC0]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm4
      vaddpd ymm6, ymm6, ymm6

      vbroadcastsd ymm15, [rip + cDLogLn2Hi]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7
      vbroadcastsd ymm15, [rip + cDLogLn2Lo]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7


      vdivpd ymm7, ymm12, ymm0
      vaddpd ymm6, ymm6, ymm7
      vbroadcastsd ymm15, [rip + cDHalf]
      vmulpd ymm6, ymm6, ymm15

      vbroadcastsd ymm15, [rip + cDOne]
      vcmppd ymm9, ymm8, ymm15, 0
      vmovupd ymm15, [rip + cDPosInf8]
      vblendvpd ymm6, ymm6, ymm15, ymm9
      vbroadcastsd ymm15, [rip + cDOne]
      vcmppd ymm9, ymm8, ymm15, 14
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm6, ymm6, ymm15, ymm9
      vcmppd ymm9, ymm10, ymm10, 3
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm6, ymm6, ymm15, ymm9

      vorpd ymm6, ymm6, ymm11
      vmovupd [rcx + rax], ymm6
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVXMatrixAsinhRow(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm10, [rdx + rax]         // original x
      vmovupd ymm15, [rip + cDSignMask8]
      vandpd ymm11, ymm10, ymm15         // sign(x)
      vandpd ymm8, ymm10, [rip + cDAbsMask8]  // ax

      vmulpd ymm1, ymm8, ymm8
      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm2, ymm1, ymm15
      vsqrtpd ymm2, ymm2
      vaddpd ymm3, ymm2, ymm15
      vdivpd ymm4, ymm1, ymm3
      vaddpd ymm5, ymm8, ymm4
      vaddpd ymm0, ymm5, ymm15
      vsubpd ymm12, ymm15, ymm0
      vaddpd ymm12, ymm12, ymm5
      vdivpd ymm9, ymm12, ymm0           // c/u

      vbroadcastsd ymm15, [rip + cDAsinhLarge]
      vcmppd ymm13, ymm8, ymm15, 14
      vblendvpd ymm0, ymm0, ymm8, ymm13  // log input

      vmovupd ymm1, [rip + cDAbsMask8]
      vandpd ymm1, ymm0, ymm1            // y = |x|

      vbroadcastsd ymm15, [rip + cDLogMinNorm]
      vcmppd ymm13, ymm1, ymm15, 1       // subnormal
      vbroadcastsd ymm15, [rip + cDLogSubScale]
      vmulpd ymm4, ymm1, ymm15
      vblendvpd ymm1, ymm1, ymm4, ymm13

      vpsrlq ymm2, ymm1, 52
      vpand ymm2, ymm2, [rip + cDExpMask8]
      vpsubq ymm2, ymm2, [rip + cDInt1023_8]
      vpaddq ymm2, ymm2, [rip + cDExpMagicBits8]
      vbroadcastsd ymm15, [rip + cDExpMagic]
      vsubpd ymm2, ymm2, ymm15           // e as double
      vbroadcastsd ymm15, [rip + cDFiftyFour]
      vsubpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm13  // e -= 54 for subnormal

      vpand ymm3, ymm1, [rip + cDInvMant8]
      vpor ymm3, ymm3, [rip + cDExpMant8]

      vbroadcastsd ymm15, [rip + cDLogSqrt2]
      vcmppd ymm14, ymm3, ymm15, 14      // m > sqrt2
      vbroadcastsd ymm15, [rip + cDHalf]
      vmulpd ymm4, ymm3, ymm15
      vblendvpd ymm3, ymm3, ymm4, ymm14
      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm14

      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm4, ymm3, ymm15
      vaddpd ymm5, ymm3, ymm15
      vdivpd ymm4, ymm4, ymm5            // z
      vmulpd ymm5, ymm4, ymm4            // z^2

      vbroadcastsd ymm6, [rip + cDLogC9]
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC8]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC7]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC6]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC5]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC4]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC3]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC2]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC1]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC0]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm4
      vaddpd ymm6, ymm6, ymm6

      vbroadcastsd ymm15, [rip + cDLogLn2Hi]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7
      vbroadcastsd ymm15, [rip + cDLogLn2Lo]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7


      vbroadcastsd ymm15, [rip + cDLn2]
      vaddpd ymm7, ymm6, ymm15
      vaddpd ymm6, ymm6, ymm9
      vbroadcastsd ymm15, [rip + cDAsinhLarge]
      vcmppd ymm13, ymm8, ymm15, 14
      vblendvpd ymm6, ymm6, ymm7, ymm13

      vmovupd ymm15, [rip + cDPosInf8]
      vcmppd ymm13, ymm8, ymm15, 0
      vblendvpd ymm6, ymm6, ymm15, ymm13
      vcmppd ymm13, ymm10, ymm10, 3
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm6, ymm6, ymm15, ymm13

      vorpd ymm6, ymm6, ymm11
      vmovupd [rcx + rax], ymm6
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


procedure AVXMatrixAcoshRow(Dest, Src : PDouble; Width : NativeInt); assembler;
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
      vmovupd ymm10, [rdx + rax]         // original x
      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm1, ymm10, ymm15
      vbroadcastsd ymm15, [rip + cDTwo]
      vaddpd ymm2, ymm1, ymm15
      vmulpd ymm3, ymm1, ymm2
      vsqrtpd ymm4, ymm3
      vaddpd ymm5, ymm1, ymm4
      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm0, ymm5, ymm15
      vsubpd ymm12, ymm15, ymm0
      vaddpd ymm12, ymm12, ymm5
      vdivpd ymm9, ymm12, ymm0

      vbroadcastsd ymm15, [rip + cDAsinhLarge]
      vcmppd ymm13, ymm10, ymm15, 14
      vblendvpd ymm0, ymm0, ymm10, ymm13

      vmovupd ymm1, [rip + cDAbsMask8]
      vandpd ymm1, ymm0, ymm1            // y = |x|

      vbroadcastsd ymm15, [rip + cDLogMinNorm]
      vcmppd ymm13, ymm1, ymm15, 1       // subnormal
      vbroadcastsd ymm15, [rip + cDLogSubScale]
      vmulpd ymm4, ymm1, ymm15
      vblendvpd ymm1, ymm1, ymm4, ymm13

      vpsrlq ymm2, ymm1, 52
      vpand ymm2, ymm2, [rip + cDExpMask8]
      vpsubq ymm2, ymm2, [rip + cDInt1023_8]
      vpaddq ymm2, ymm2, [rip + cDExpMagicBits8]
      vbroadcastsd ymm15, [rip + cDExpMagic]
      vsubpd ymm2, ymm2, ymm15           // e as double
      vbroadcastsd ymm15, [rip + cDFiftyFour]
      vsubpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm13  // e -= 54 for subnormal

      vpand ymm3, ymm1, [rip + cDInvMant8]
      vpor ymm3, ymm3, [rip + cDExpMant8]

      vbroadcastsd ymm15, [rip + cDLogSqrt2]
      vcmppd ymm14, ymm3, ymm15, 14      // m > sqrt2
      vbroadcastsd ymm15, [rip + cDHalf]
      vmulpd ymm4, ymm3, ymm15
      vblendvpd ymm3, ymm3, ymm4, ymm14
      vbroadcastsd ymm15, [rip + cDOne]
      vaddpd ymm4, ymm2, ymm15
      vblendvpd ymm2, ymm2, ymm4, ymm14

      vbroadcastsd ymm15, [rip + cDOne]
      vsubpd ymm4, ymm3, ymm15
      vaddpd ymm5, ymm3, ymm15
      vdivpd ymm4, ymm4, ymm5            // z
      vmulpd ymm5, ymm4, ymm4            // z^2

      vbroadcastsd ymm6, [rip + cDLogC9]
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC8]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC7]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC6]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC5]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC4]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC3]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC2]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC1]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm5
      vbroadcastsd ymm7, [rip + cDLogC0]
      vaddpd ymm6, ymm6, ymm7
      vmulpd ymm6, ymm6, ymm4
      vaddpd ymm6, ymm6, ymm6

      vbroadcastsd ymm15, [rip + cDLogLn2Hi]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7
      vbroadcastsd ymm15, [rip + cDLogLn2Lo]
      vmulpd ymm7, ymm2, ymm15
      vaddpd ymm6, ymm6, ymm7


      vbroadcastsd ymm15, [rip + cDLn2]
      vaddpd ymm7, ymm6, ymm15
      vaddpd ymm6, ymm6, ymm9
      vbroadcastsd ymm15, [rip + cDAsinhLarge]
      vcmppd ymm13, ymm10, ymm15, 14
      vblendvpd ymm6, ymm6, ymm7, ymm13

      vmovupd ymm15, [rip + cDPosInf8]
      vcmppd ymm13, ymm10, ymm15, 0
      vblendvpd ymm6, ymm6, ymm15, ymm13
      vbroadcastsd ymm15, [rip + cDOne]
      vcmppd ymm13, ymm10, ymm15, 1
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm6, ymm6, ymm15, ymm13
      vcmppd ymm13, ymm10, ymm10, 3
      vmovupd ymm15, [rip + cDNan8]
      vblendvpd ymm6, ymm6, ymm15, ymm13

      vmovupd [rcx + rax], ymm6
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;


end.
