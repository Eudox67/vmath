// ###########################################################
// #### vmath - double-precision matrix and numerical library
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###########################################################

unit TestCBORNested;

{$MODE OBJFPC}{$H+}

interface

uses
  Classes, SysUtils, Types, fpcunit, testutils, testregistry,
  BaseMathPersistence, CBORReadWrite, CBOR, MathUtilFunc;

type
  TIntArrList = array of TIntegerDynArray;

  // A simple persistence class to hold our nested test data
  TNestedData = class(TBaseMathPersistence)
  private
    FAdjList: TIntArrList;
    FName: String;
  public
    constructor Create;
    class function ClassIdentifier : String; override;
    procedure DefineProps; override;
    function PropTypeOfName(const Name: string): TPropType; override;
    procedure OnLoadBeginList(const Name: String; count: integer); override;
    procedure OnLoadListIntArr(const Value: TIntegerDynArray); override;
    procedure OnLoadEndList; override;
    procedure OnLoadStringProperty(const Name, Value: String); override;
    property AdjList: TIntArrList read FAdjList;
    property Name: String read FName;
  end;

  // The test fixture
  TTestCBORNested = class(TTestCase)
  published
    procedure TestNestedArray;
    procedure TestLengthBoundaries;
  end;

implementation

{ TNestedData }

// the persistence layer resolves a serialised object through the class
// identifier, so it has to be stable and the class has to be registered
class function TNestedData.ClassIdentifier : String;
begin
  Result := 'NestedData';
end;

constructor TNestedData.Create;
begin
  inherited Create;
  FName := '';
end;

procedure TNestedData.DefineProps;
var
  i: Integer;
begin
  AddStringProperty('Name', FName);
  BeginList('AdjList', Length(FAdjList));
  for i := 0 to High(FAdjList) do
    AddListIntArr(FAdjList[i]);
  EndList;
end;

function TNestedData.PropTypeOfName(const Name: string): TPropType;
begin
  if SameText(Name, 'Name') then
    Exit(ptString);
  if SameText(Name, 'AdjList') then
    Exit(ptList);
  Result := inherited PropTypeOfName(Name);
end;

procedure TNestedData.OnLoadBeginList(const Name: String; count: integer);
begin
  if SameText(Name, 'AdjList') then
    SetLength(FAdjList, count);
end;

procedure TNestedData.OnLoadListIntArr(const Value: TIntegerDynArray);
var
  i: Integer;
begin
  // Find the next empty slot in FAdjList to place the array
  for i := 0 to High(FAdjList) do
  begin
    if not Assigned(FAdjList[i]) then
    begin
      FAdjList[i] := Value;
      Exit;
    end;
  end;
end;

procedure TNestedData.OnLoadEndList;
begin
end;

procedure TNestedData.OnLoadStringProperty(const Name, Value: String);
begin
  if SameText(Name, 'Name') then
    FName := Value;
end;

{ TTestCBORNested }

procedure TTestCBORNested.TestNestedArray;
var
  Reader: TCBORReaderWriter;
  Stream: TMemoryStream;
  OriginalData, LoadedData: TNestedData;
  i, j: Integer;
begin
  Stream := TMemoryStream.Create;
  Reader := TCBORReaderWriter.Create;
  OriginalData := TNestedData.Create;
  // the finally block frees this, so it must be defined even when loading raises
  LoadedData := nil;

  try
    OriginalData.FName := 'TestGraph';
    SetLength(OriginalData.FAdjList, 3);
    SetLength(OriginalData.FAdjList[0], 2);
    OriginalData.FAdjList[0][0] := 1;
    OriginalData.FAdjList[0][1] := 2;
    SetLength(OriginalData.FAdjList[1], 1);
    OriginalData.FAdjList[1][0] := 0;
    SetLength(OriginalData.FAdjList[2], 3);
    OriginalData.FAdjList[2][0] := 0;
    OriginalData.FAdjList[2][1] := 1;
    OriginalData.FAdjList[2][2] := 42;

    OriginalData.SaveToStream(Stream, TCBORReaderWriter);

    Stream.Position := 0;

    LoadedData := TNestedData(Reader.LoadFromStream(Stream));

    AssertEquals('Class name should match', OriginalData.ClassName, LoadedData.ClassName);
    AssertEquals('Name property should match', OriginalData.FName, LoadedData.FName);
    AssertEquals('AdjList should have correct length', Length(OriginalData.FAdjList), Length(LoadedData.FAdjList));

    for i := 0 to High(OriginalData.FAdjList) do
    begin
      AssertEquals(Format('Length of sub-array %d should match', [i]),
        Length(OriginalData.FAdjList[i]), Length(LoadedData.FAdjList[i]));
      for j := 0 to High(OriginalData.FAdjList[i]) do
      begin
        AssertEquals(Format('Value at [%d][%d] should match', [i, j]),
          OriginalData.FAdjList[i][j], LoadedData.FAdjList[i][j]);
      end;
    end;

  finally
    OriginalData.Free;
    LoadedData.Free;
    Reader.Free;
    Stream.Free;
  end;
end;

{ A byte string, a text string and an unsigned integer at each length-header
  boundary: one byte (255), two bytes (256, 65535) and four bytes (65536). The
  two-byte header used to be computed by reassigning the variable that held the
  payload length, and SwapEndian32's low two bytes are zero for a 16-bit value, so
  256 bytes went out as a header of 0 followed by 65536 bytes read past the
  buffer. Found by a FIRE state dict whose tensor was exactly 64 floats (256
  bytes); nothing shorter than 256 ever reached that branch. }
procedure TTestCBORNested.TestLengthBoundaries;
const
  LENS: array[0..3] of Integer = (255, 256, 65535, 65536);
var
  Stream: TMemoryStream;
  W: TCBORWriter;
  R: TCBORReader;
  Buf: array of Byte;
  Text: UTF8String;
  ReadBack: TBytes;
  I, J, N: Integer;
begin
  for I := 0 to High(LENS) do
  begin
    N := LENS[I];
    Stream := TMemoryStream.Create;
    try
      SetLength(Buf, N);
      for J := 0 to N - 1 do
        Buf[J] := Byte(J * 7 + 3);
      SetLength(Text, N);
      for J := 1 to N do
        Text[J] := AnsiChar(65 + (J mod 26));

      W.Init(Stream);
      W.WriteBytes(Buf[0], N);
      W.WriteText(Text);
      W.WriteUInt(N);

      Stream.Position := 0;
      R.Init(Stream);

      ReadBack := R.ReadBytes;
      AssertEquals(Format('byte string length %d', [N]), N, Length(ReadBack));
      for J := 0 to N - 1 do
        if ReadBack[J] <> Buf[J] then
        begin
          Fail(Format('byte string %d differs at %d: %d vs %d',
            [N, J, ReadBack[J], Buf[J]]));
          Break;
        end;

      AssertEquals(Format('text length %d', [N]), Text, R.ReadText);
      AssertTrue(Format('uint %d', [N]), R.ReadUInt = UInt64(N));
    finally
      Stream.Free;
    end;
  end;
end;

initialization
  RegisterMathIO(TNestedData);
  RegisterTest(TTestCBORNested);
end.
