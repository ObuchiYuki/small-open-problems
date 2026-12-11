-- This file checks arithmetic on the constants proved in the three separate bias files.
theorem bias_arithmetic :
    8 * (2048 : Int) = 16384 ∧
    128 * (1152 : Int) = 9 * 16384 ∧
    256 * (1728 : Int) = 27 * 16384 ∧
    1024 * (2048 : Int) * 1152 * 1728 < (16384 : Int)^3 := by decide
#print axioms bias_arithmetic