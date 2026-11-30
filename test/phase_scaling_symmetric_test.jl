x = collect(range(-20.0, 20.0; length=81))
mask = trues(length(x))
mk(type) = CLEARSWI.createphasemask!(copy(x), mask, type, 40)

pos, neg, sym = mk(:tanh), mk(:negativetanh), mk(:symmetrictanh)
@test sym ≈ pos .+ neg .- 1
@test sym ≈ reverse(sym)
@test sym[41] ≈ tanh(1) && argmax(sym) == 41
@test sym[1] < 0.01 && sym[end] < 0.01
@test all(0 .<= sym .<= 1)

# independent of the phase sign
m1 = CLEARSWI.createphasemask!(copy(x), mask, :symmetrictanh, 4)
m2 = CLEARSWI.createphasemask!(.-x, mask, :symmetrictanh, 4)
@test m1 ≈ reverse(m2)
