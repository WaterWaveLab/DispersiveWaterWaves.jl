using DispersiveWaterWaves, WaterWaveBase

box = PeriodicBoxDomain(80.0, 513; depth=1, gravity=9.81)
for equation in (KortewegDeVries, Whitham, Boussinesq, SerreGreenNaghdi)
    p = equation(box)
    w, c = solitary_wave(p, 0.3)
    small = frequency(p, 3) / sqrt(3 * 9.81 * tanh(3))
    println(rpad(equation, 18), round(c; digits=3), " m/s, ",
            round(100small - 100; digits=1), " per cent")
end
