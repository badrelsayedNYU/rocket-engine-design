Dim sw As Object, dr As Object, vsc As Double, xmax As Double
Const W As String = "@W@"
Const DRT As String = "C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2027\templates\Drawing.DRWDOT"
Const FMT As String = "C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2027\lang\english\sheetformat\a2 - iso.slddrt"
Sub LG(ByVal s As String)
Open W & "\out\build.txt" For Append As #9: Print #9, s: Close #9
End Sub
Function NP() As Object
Dim m As Object
Set m = sw.NewDocument(sw.GetUserPreferenceStringValue(8), 0, 0, 0)
If m Is Nothing Then Set m = sw.NewDocument("C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2027\templates\Part.PRTDOT", 0, 0, 0)
m.ClearSelection2 True
m.Extension.SelectByID2 "Front Plane", "PLANE", 0, 0, 0, False, 0, Nothing, 0
m.Extension.SelectByID2 "Right Plane", "PLANE", 0, 0, 0, True, 0, Nothing, 0
m.InsertAxis2 True
m.FeatureByPositionReverse(0).Name = "EngineAxis"
Set NP = m
End Function
Sub SkOpen(m As Object)
' sketch on the Front plane with the engine axis as centreline; x = radius, y = axial, mm
m.ClearSelection2 True
m.Extension.SelectByID2 "Front Plane", "PLANE", 0, 0, 0, False, 0, Nothing, 0
m.SketchManager.InsertSketch True
m.SketchManager.AddToDB = True
m.SketchManager.CreateCenterLine 0, -0.5, 0, 0, 0.5, 0
End Sub
Sub Draw(m As Object, ByVal s As String)
' "L r y r y ..." = polyline, "S r y r y ..." = spline through the points
Dim p() As String, i As Long, n As Long, a() As Double
p = Split(s, " "): n = UBound(p) \ 2
If p(0) = "L" Then
  For i = 0 To n - 2
    m.SketchManager.CreateLine Val(p(1 + 2 * i)) / 1000, Val(p(2 + 2 * i)) / 1000, 0, Val(p(3 + 2 * i)) / 1000, Val(p(4 + 2 * i)) / 1000, 0
  Next i
Else
  ReDim a(3 * n - 1)
  For i = 0 To n - 1
    a(3 * i) = Val(p(1 + 2 * i)) / 1000: a(3 * i + 1) = Val(p(2 + 2 * i)) / 1000: a(3 * i + 2) = 0
  Next i
  m.SketchManager.CreateSpline (a)
End If
End Sub
Sub RevEnd(m As Object, ByVal ang As Double, ByVal cut As Boolean, ByVal what As String)
Dim f As Object
m.SketchManager.AddToDB = False
m.SketchManager.InsertSketch True
Set f = m.FeatureManager.FeatureRevolve2(True, True, False, cut, False, False, 0, 0, ang, 0, False, False, 0, 0, 0, 0, 0, True, True, True)
If f Is Nothing Then LG "  FAILED " & what
End Sub
Sub Pat(m As Object, ByVal n As Integer, ByVal spacing As Double, ByVal flip As Boolean)
' circular pattern of the last feature about the engine axis
Dim f As Object, g As Object
Set f = m.FeatureByPositionReverse(0)
m.ClearSelection2 True
m.Extension.SelectByID2 "EngineAxis", "AXIS", 0, 0, 0, False, 1, Nothing, 0
f.Select2 True, 4
Set g = m.FeatureManager.FeatureCircularPattern5(n, spacing, flip, "NULL", False, False, False, False, False, False, 1, 0.1, "NULL", False)
If g Is Nothing Then LG "  FAILED pattern"
End Sub
Sub Done(m As Object, ByVal nm As String, ByVal rho As Double, ByVal cr As Integer, ByVal cg As Integer, ByVal cb As Integer, ByVal mat As String)
Dim e As Long, wn As Long, mp As Object, v(8) As Double, vol As Double, b As Variant, f As Object
m.ForceRebuild3 False
m.Extension.SetUserPreferenceDouble 7, 0, rho * 1000
Set mp = m.Extension.CreateMassProperty
vol = mp.Volume * 1000000#
v(0) = cr / 255: v(1) = cg / 255: v(2) = cb / 255: v(3) = 1: v(4) = 1: v(5) = 0.4: v(6) = 0.4: v(7) = 0: v(8) = 0
m.MaterialPropertyValues = (v)
b = m.GetBodies2(0, True)
Set f = b(0).GetFirstFace
Do While Not f Is Nothing
  f.MaterialPropertyValues = (v)
  Set f = f.GetNextFace
Loop
m.Extension.CustomPropertyManager("").Add3 "Description", 30, Replace(nm, "_", " "), 2
m.Extension.CustomPropertyManager("").Add3 "Material", 30, mat, 2
m.Extension.CustomPropertyManager("").Add3 "Weight", 30, Format(vol * rho / 1000, "0.00") & " kg", 2
m.Extension.SaveAs3 W & "\native\" & nm & ".SLDPRT", 0, 1, Nothing, Nothing, e, wn
Open W & "\out\part_mass.csv" For Append As #8
Print #8, nm & "," & Format(vol, "0.00") & "," & Format(rho, "0.000") & "," & Format(vol * rho / 1000, "0.000") & "," & (UBound(b) + 1)
Close #8
LG nm & " err=" & e & " bodies=" & (UBound(b) + 1) & " volume cm3 " & Format(vol, "0.00") & " mass kg " & Format(vol * rho / 1000, "0.000")
b = Empty: Set f = Nothing: Set mp = Nothing
If Not nm Like "*_half" Then m.Extension.SaveAs3 W & "\stl\" & nm & ".STL", 0, 1, Nothing, Nothing, e, wn
sw.CloseDoc m.GetTitle
End Sub
Sub Shot(a As Object, ByVal v As String, ByVal id As Integer, ByVal nm As String, ByVal roll As Double)
a.ClearSelection2 True
a.ShowNamedView2 v, id
If roll <> 0 Then a.ActiveView.RollBy roll
a.ViewZoomtofit2
a.GraphicsRedraw2
a.SaveBMP W & "\out\" & nm & ".bmp", 2400, 1350
End Sub
Function Asm(ByVal nm As String, ByVal p1 As String, ByVal p2 As String) As Object
' both parts share the engine axis and origin, so they are placed at the origin and fixed
Dim a As Object, pd As Object, e As Long, wn As Long, nms(1) As String, tr(31) As Double, cs(1) As String, comps As Variant, i As Integer
nms(0) = W & "\native\" & p1 & ".SLDPRT": nms(1) = W & "\native\" & p2 & ".SLDPRT"
For i = 0 To 1
  tr(16 * i) = 1: tr(16 * i + 4) = 1: tr(16 * i + 8) = 1: tr(16 * i + 12) = 1
  Set pd = sw.OpenDoc6(nms(i), 1, 1, "", e, wn): pd.Visible = False
Next i
Set a = sw.NewDocument(sw.GetUserPreferenceStringValue(9), 0, 0, 0)
If a Is Nothing Then Set a = sw.NewDocument("C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2027\templates\Assembly.ASMDOT", 0, 0, 0)
comps = a.AddComponents3((nms), (tr), (cs))
For i = 0 To UBound(comps)
  comps(i).Select4 False, Nothing, False
  a.FixComponent
Next i
a.ForceRebuild3 False
a.Extension.SaveAs3 W & "\native\" & nm & ".SLDASM", 0, 1, Nothing, Nothing, e, wn
Dim mp As Object, im As Object, r As Variant
Set mp = a.Extension.CreateMassProperty
Set im = a.InterferenceDetectionManager
im.TreatCoincidenceAsInterference = False
r = im.GetInterferences
LG nm & " save err=" & e & " mass kg " & Format(mp.Mass, "0.000") & " interferences " & im.GetInterferenceCount
im.Done
Set Asm = a
End Function
Function Ent(b As Variant, ByVal tok As String) As Object
' "C cx cy cz r" = circular edge; mm in part coordinates
Dim p() As String, e As Variant, c As Object, q As Variant
p = Split(Trim(tok), " ")
For Each e In b(0).GetEdges
  Set c = e.GetCurve
  If c.IsCircle Then
    q = c.CircleParams
    If Abs(q(0) * 1000 - Val(p(1))) < 0.02 And Abs(q(1) * 1000 - Val(p(2))) < 0.02 And Abs(q(2) * 1000 - Val(p(3))) < 0.02 And Abs(q(6) * 1000 - Val(p(4))) < 0.02 Then
      Set Ent = e: Exit Function
    End If
  End If
Next
LG "  NOT FOUND " & tok
End Function
Function View(ByVal path As String, ByVal nm As String, ByVal x As Double, ByVal y As Double, ByVal ang As Double, ByVal mode As Integer) As Object
Dim v As Object
Set v = dr.CreateDrawViewFromModelView3(path, nm, x, y, 0)
If ang <> 0 Then v.Angle = ang
v.ScaleDecimal = vsc
v.SetDisplayMode3 False, mode, False, True
Set View = v
End Function
Sub Note(ByVal s As String, ByVal x As Double, ByVal y As Double)
Dim n As Object
dr.ClearSelection2 True
Set n = dr.InsertNote(Replace(s, "~", vbCrLf))
If Not n Is Nothing Then n.GetAnnotation.SetPosition x, y, 0
End Sub
Sub Dims(v As Object, ve As Object, b As Variant, ByVal spec As String)
' view,type,entity,entity: S = side view, E = end view; H = distance along the sheet's horizontal, D = diameter
Dim g As Variant, p() As String, k As Integer, o As Variant, oe As Variant, nS As Integer, nE As Integer, t As Object, d As Object, e1 As Object, e2 As Object
o = v.GetOutline: oe = ve.GetOutline: g = Split(spec, ";")
For k = 0 To UBound(g)
  p = Split(g(k), ",")
  If p(0) = "S" Then Set t = v Else Set t = ve
  dr.ClearSelection2 True
  dr.ActivateView t.Name
  Set e1 = Ent(b, p(2)): Set e2 = Nothing: Set d = Nothing
  If Len(Trim(p(3))) > 0 Then Set e2 = Ent(b, p(3))
  If Not e1 Is Nothing Then t.SelectEntity e1, False
  If Not e2 Is Nothing Then t.SelectEntity e2, True
  If p(1) = "D" Then
    Set d = dr.AddDiameterDimension2((oe(0) + oe(2)) / 2 + ((oe(2) - oe(0)) / 2 + 0.012) * Cos(0.45 + 0.4 * nE), oe(1) + ((oe(2) - oe(0)) / 2 + 0.012) * Sin(0.45 + 0.4 * nE), 0): nE = nE + 1   ' leaders fan out from the centre
  Else
    Set d = dr.AddHorizontalDimension2((o(0) + o(2)) / 2, o(1) - 0.009 - 0.009 * nS, 0): nS = nS + 1
  End If
  If d Is Nothing Then LG "  NO DIM " & g(k)
Next k
dr.ClearSelection2 True
End Sub
