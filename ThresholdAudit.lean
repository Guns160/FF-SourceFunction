import Std

/- Independent checks of implications, not axioms about QCD. No Mathlib needed.
   In the first two checks set ε = 1/n for n ≥ 1. Integer bounds suffice:
   any finite nonnegative real big-O constant has an integer upper bound. -/
namespace ThresholdAudit

-- A fixed offset 1/d, however small, cannot satisfy 1/d ≤ C/n eventually.
-- This version is written after multiplying by d*n.
theorem fixedOffset (d : Nat) (_hd : 0 < d) :
    ¬ ∃ C N : Nat, ∀ n : Nat, N ≤ n → 0 < n → n ≤ C*d := by
  rintro ⟨C,N,h⟩
  have hh := h (C*d+N+1) (by omega) (by omega)
  omega

-- If A = n and A' = n*(1+1/n²) then n²*(A'²-A²) = 2*n²+1.
theorem squareIdentity (n : Nat) :
    (n*n+1)*(n*n+1) = (n*n)*(n*n) + 2*(n*n)+1 := by
  simp [Nat.add_mul, Nat.mul_add, Nat.two_mul, Nat.add_assoc]

-- In particular |A'²-A²| is not O(1/n²). Again clear denominators first.
theorem noAbsoluteBound :
    ¬ ∃ C N : Nat, ∀ n : Nat, N ≤ n → 0 < n →
      (n*n+1)*(n*n+1) ≤ (n*n)*(n*n) + C := by
  rintro ⟨C,N,h⟩
  let n := C+N+1
  have hn : C < n := by unfold n; omega
  have hh := h n (by unfold n; omega) (by omega)
  rw [squareIdentity] at hh
  have hs : n ≤ n*n := by
    simpa using Nat.mul_le_mul_left n (show 1 ≤ n by omega)
  omega

-- For any finite scale-separation factor B, take Λ = n², p = n, k = 1.
-- Then B*k < p AND B*p < Λ. Units are arbitrary; divide by n² to fix Λ = 1.
theorem intermediateMomentum (B : Nat) :
    ∃ n : Nat, B < n ∧ B*n < n*n := by
  exact ⟨B+1, by omega, Nat.mul_lt_mul_of_pos_right (by omega) (by omega)⟩

-- Real two-mode example for (2.15): U = diag(1,-1) preserves the full pairing
-- on transforming BOTH the state and the probe, not the fixed probe (1,1).
def pairing (a b x y : Int) := (a*x+b*y)^2

theorem jointInvariant (a b x y : Int) :
    pairing a (-b) x (-y) = pairing a b x y := by
  unfold pairing
  rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]

theorem fixedProbeChanges :
    pairing 1 1 1 1 = 4 ∧ pairing 1 (-1) 1 1 = 0 := by decide

-- Integer specialization of the last algebraic step of revised (6).
-- a = leading norm; d bounds the remainder norm; cross = real inner product.
-- Cauchy-Schwarz and nonnegativity are inputs here, NOT proved by this lemma.
theorem squaredErrorBound (a d cross residualSq : Int)
    (lower : -(a*d) ≤ cross) (upper : cross ≤ a*d)
    (hn : 0 ≤ residualSq) (hs : residualSq ≤ d*d) :
    -(2*(a*d)+d*d) ≤ (a*a+2*cross+residualSq)-a*a ∧
    (a*a+2*cross+residualSq)-a*a ≤ 2*(a*d)+d*d := by
  omega

-- The diagonal approximation adds an independent error budget, as in (9).
theorem combinedBound (y c kp m s : Int)
    (h : -m ≤ y-c ∧ y-c ≤ m) (g : -s ≤ c-kp ∧ c-kp ≤ s) :
    -(m+s) ≤ y-kp ∧ y-kp ≤ m+s := by
  omega

#print axioms squaredErrorBound
#print axioms combinedBound
#print axioms fixedOffset
#print axioms squareIdentity
#print axioms noAbsoluteBound
#print axioms intermediateMomentum
#print axioms jointInvariant
#print axioms fixedProbeChanges
end ThresholdAudit
