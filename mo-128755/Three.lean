import Std

/-!
Three consecutive Hamming windows, after MathOverflow 128755.
All sums are unnormalised. Each branch chooses one independent fair bit.
Lean 4.33.1, standard library only.
-/
namespace Three

def bit (a b : Bool) : Nat := if a == b then 0 else 1

abbrev Score := Nat → Nat → Nat → Nat

/-- Sum a terminal score over the remaining n letters. b,c are consecutive
text bits. For each pattern bit a and new text bit d, advance to (c,d). -/
def scan (f : Score) : Nat → Bool → Bool → Nat → Nat → Nat → Nat
  | 0, _, _, x, y, z => f x y z
  | n+1, b, c, x, y, z =>
    let step := fun a d => scan f n c d (x + bit a b) (y + bit a c) (z + bit a d)
    step false false + step false true + step true false + step true true

/-- Sum over the four initial text prefixes. The denominator is 4 * 4^n. -/
def total (n : Nat) (f : Score) : Nat :=
  let start := fun b c => scan f n b c 0 0 0
  start false false + start false true + start true false + start true true

def gap (x y : Nat) := (x - y) + (y - x)
def lo : Score := fun x y z => min x (min y z)
def hi : Score := fun x y z => max x (max y z)

/-- Two independent mismatch counts, four equally weighted increments. -/
def walks (g : Nat → Nat → Nat) : Nat → Nat → Nat → Nat
  | 0, x, y => g x y
  | n+1, x, y => walks g n x y + walks g n x (y+1) +
                 walks g n (x+1) y + walks g n (x+1) (y+1)

theorem firstThird (g : Nat → Nat → Nat) (n : Nat) (b c : Bool) (x y z : Nat) :
    scan (fun i _ k => g i k) n b c x y z = walks g n x z := by
  induction n generalizing b c x y z with
  | zero => rfl
  | succ n ih => cases b <;> simp only [scan, ih, walks] <;> simp [bit] <;> omega

theorem secondThird (g : Nat → Nat → Nat) (n : Nat) (b c : Bool) (x y z : Nat) :
    scan (fun _ j k => g j k) n b c x y z = walks g n y z := by
  induction n generalizing b c x y z with
  | zero => rfl
  | succ n ih => cases c <;> simp only [scan, ih, walks] <;> simp [bit] <;> omega

-- Averaging c is essential for this pair. Given b and c, the first two
-- mismatch indicators share the same fresh pattern bit.
theorem firstSecond (g : Nat → Nat → Nat) (n : Nat) (b : Bool) (x y z t : Nat) :
    scan (fun i j _ => g i j) n b false x y z +
    scan (fun i j _ => g i j) n b true x y t = 2 * walks g n x y := by
  induction n generalizing b x y z t with
  | zero => simp [scan, walks, Nat.two_mul]
  | succ n ih =>
    have pair (c a : Bool) (w : Nat) :
        scan (fun i j _ => g i j) n c false (x + bit a b) (y + bit a c) (w + bit a false) +
        scan (fun i j _ => g i j) n c true (x + bit a b) (y + bit a c) (w + bit a true) =
        2 * walks g n (x + bit a b) (y + bit a c) := by
      apply ih
    have h1 := pair false false z
    have h2 := pair false true z
    have h3 := pair true false t
    have h4 := pair true true t
    cases b <;> simp [scan, walks, bit] at h1 h2 h3 h4 ⊢ <;> omega

def gaps : Score := fun i j k => gap i j + gap i k + gap j k

theorem spread (x y z : Nat) : gaps x y z + 2 * lo x y z = 2 * hi x y z := by
  unfold gaps gap lo hi
  omega

theorem linear (f g : Score) (n : Nat) :
    total n (fun i j k => f i j k + g i j k) = total n f + total n g := by
  have h (m : Nat) (b c : Bool) (x y z : Nat) :
      scan (fun i j k => f i j k + g i j k) m b c x y z =
      scan f m b c x y z + scan g m b c x y z := by
    induction m generalizing b c x y z with
    | zero => rfl
    | succ m ih => simp only [scan, ih]; omega
  simp only [total, h]
  omega

theorem mirror (n : Nat) (b c : Bool) (x y z u v w r : Nat)
    (hx : x+u=r) (hy : y+v=r) (hz : z+w=r) :
    scan lo n b c x y z + scan hi n b c u v w = 4^n * (r+n) := by
  induction n generalizing b c x y z u v w r with
  | zero => simp [scan, lo, hi]; omega
  | succ n ih =>
    have branch (a d : Bool) :
        scan lo n c d (x + bit a b) (y + bit a c) (z + bit a d) +
        scan hi n c d (u + bit (!a) b) (v + bit (!a) c) (w + bit (!a) d) =
        4^n * (r+1+n) := by
      apply ih <;> cases a <;> cases b <;> cases c <;> cases d <;> simp [bit] <;> omega
    have h1 := branch false false
    have h2 := branch false true
    have h3 := branch true false
    have h4 := branch true true
    simp only [Bool.not_false, Bool.not_true] at h1 h2 h3 h4
    rw [Nat.pow_succ, Nat.mul_assoc, Nat.mul_left_comm (4^n) 4, show r+n.succ=r+1+n by omega]
    simp only [scan]
    omega

theorem sumGaps (n : Nat) : total n gaps = 12 * walks gap n 0 0 := by
  unfold gaps
  rw [linear _ (fun _ j k => gap j k), linear (fun i j _ => gap i j) (fun i _ k => gap i k)]
  have h1 := firstSecond gap n false 0 0 0 0
  have h2 := firstSecond gap n true 0 0 0 0
  simp only [total, firstThird, secondThird]
  omega

theorem totalRange (n : Nat) : total n gaps + 2 * total n lo = 2 * total n hi := by
  have eq : (fun i j k => gaps i j k + (lo i j k + lo i j k)) =
      (fun i j k => hi i j k + hi i j k) := by
    funext i j k
    simpa only [Nat.two_mul] using spread i j k
  have h := congrArg (total n) eq
  rw [linear, linear lo lo, linear hi hi] at h
  omega

theorem totalMirror (n : Nat) : total n lo + total n hi = 4 * (4^n * n) := by
  have h (b c : Bool) := mirror n b c 0 0 0 0 0 0 0 rfl rfl rfl
  have h1 := h false false
  have h2 := h false true
  have h3 := h true false
  have h4 := h true true
  simp only [Nat.zero_add] at h1 h2 h3 h4
  simp only [total]
  omega

theorem reduction (n : Nat) :
    total n lo + 3 * walks gap n 0 0 = 2 * (4^n * n) := by
  have h := totalRange n
  rw [sumGaps] at h
  have := totalMirror n
  omega

def up (x y : Nat) := if x > y then 1 else 0
def down (x y : Nat) := if x < y then 1 else 0
def tie (x y : Nat) := if x = y then 1 else 0

-- Changing the sign of a single nonzero increment only matters at
-- differences -1, 0 and 1. The weights there are exactly 1, 2 and 1.
theorem crossing (n x y : Nat) :
    walks up n (x+1) y + walks down n x (y+1) =
    walks up n x (y+1) + walks down n (x+1) y + walks tie (n+1) x y := by
  induction n generalizing x y with
  | zero =>
    simp only [walks, up, down, tie]
    repeat' first | omega | split
  | succ n ih =>
    have a := ih x y
    have b := ih x (y+1)
    have c := ih (x+1) y
    have d := ih (x+1) (y+1)
    simp only [walks] at a b c d ⊢
    omega

-- Discrete integration by parts. Separating positive and negative terms
-- keeps every intermediate quantity in Nat, even off the diagonal.
theorem gapWalk (n x y : Nat) :
    walks gap n x y + y * walks up n x y + x * walks down n x y =
    x * walks up n x y + y * walks down n x y + n * walks tie n x y := by
  induction n generalizing x y with
  | zero =>
    simp only [walks, gap, up, down, Nat.zero_mul]
    split <;> split <;> simp <;> omega
  | succ n ih =>
    have a := ih x y
    have b := ih x (y+1)
    have c := ih (x+1) y
    have d := ih (x+1) (y+1)
    have e := crossing n x y
    simp only [walks, Nat.succ_mul, Nat.mul_add] at a b c d e ⊢
    omega

/-- Pascal's recurrence with zero extension to integer indices. -/
def binom : Nat → Int → Nat
  | 0, j => if j = 0 then 1 else 0
  | m+1, j => binom m j + binom m (j-1)

theorem tieWalk (n x y : Nat) :
    walks tie n x y = binom (2*n) ((n : Int) + y - x) := by
  induction n generalizing x y with
  | zero =>
    simp only [walks, tie, binom]
    split <;> split <;> omega
  | succ n ih =>
    rw [walks, ih, ih, ih, ih, Nat.mul_succ, binom, binom, binom]
    simp only [Int.natCast_succ]
    have a : (n : Int) + (y+1) - x = n+1+y-x := by omega
    have b : (n : Int) + (y+1) - (x+1) = n+y-x := by omega
    have c : (n : Int) + 1+y-x-1 = n+y-x := by omega
    have d : (n : Int) + y-x-1 = n+y-(x+1) := by omega
    rw [b, a, c, d]
    omega

/-- E[min] = n/2 - 3 n binom(2n,n) / 4^(n+1), clearing denominators. -/
theorem threeWindows (n : Nat) :
    total n lo + 3 * (n * binom (2*n) n) = 2 * (4^n * n) := by
  have h := gapWalk n 0 0
  rw [tieWalk] at h
  simp only [Nat.zero_mul, Nat.add_zero, Nat.zero_add, Int.natCast_zero, Int.add_zero, Int.sub_zero] at h
  rw [← h, reduction]

end Three

namespace Witness

/-- All possible distances to a two-bit query along a text. -/
def distances (a b : Bool) : List Bool → List Nat
  | x :: y :: tail => (Three.bit a x + Three.bit b y) :: distances a b (y :: tail)
  | _ => []

def both (f : Bool → Nat) := f false + f true

/-- Direct enumeration, independent of the recurrence in Three.scan. -/
def texts (f : List Bool → Nat) : Nat → List Bool → Nat
  | 0, word => f word
  | m+1, word => both (fun x => texts f m (x :: word))

def sumScore (k : Nat) (f : Nat → Nat) :=
  both fun a => both fun b =>
    texts (fun t => f ((distances a b t).foldl min 2)) (k+1) []

-- For n = 2 there are 4 * 2^(k+1) equally likely inputs.
-- The independent exact-hit probability at k = 3 is 1 - (3/4)^3.
theorem threeHits : sumScore 3 (fun m => if m = 0 then 1 else 0) = 38 ∧
    38 ≠ 4^3 - 3^3 := by decide

-- At k = 4, the independent mean is (3^4 + 1^4) / 4^4.
theorem fourMean : sumScore 4 id = 40 ∧ 40 * 4^4 ≠ 128 * (3^4 + 1^4) := by decide

end Witness
