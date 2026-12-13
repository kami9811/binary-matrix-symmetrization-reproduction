import Std

/- Small uniform checks for the two square actions in the binary reduction.
   The reduction, complexity statements and extremal classification
   are proved or checked separately. No external theorem library. -/
namespace Symmetrization.Square

set_option maxHeartbeats 3000000
set_option maxRecDepth 8000

abbrev Point := Fin 4
def parity (x : Point) : Bool := x.val % 2 == 1
def incident (a b : Point) : Prop := a = b ∨ a = b + 1
instance (a b : Point) : Decidable (incident a b) := by unfold incident; infer_instance
def v (k : Point) (b : Bool) (x : Point) : Point :=
  if b then k - x else k + x
def e (k : Point) (b : Bool) (x : Point) : Point :=
  if b then k - 1 - x else k + x

theorem incidence :
    ∀ k b a t, incident (v k b a) (e k b t) ↔ incident a t := by decide
theorem endpoints_determine_edge :
    ∀ x y : Point, (∀ t : Point, incident t x ↔ incident t y) → x = y := by decide
theorem both_bits :
    ∀ k b t, parity (v k b t) = xor (parity t) (parity k) ∧
      parity (e k b t) = xor (parity t) (xor (parity k) b) := by decide

theorem possible_vertex_images :
    ∀ a b c d : Point, a ≠ c → b ≠ d →
      parity a = parity c → parity b = parity d → parity a ≠ parity b →
      ∃ s : Bool, v a s 0 = a ∧ v a s 1 = b ∧ v a s 2 = c ∧ v a s 3 = d := by
  decide

theorem square_condition :
    ∀ k b, ((∀ t, v k b (v k b t) = t ∧ e k b (e k b t) = t) ↔
      ¬(parity k = true ∧ xor (parity k) b = true)) := by decide

def toggle (k l : Point) (b c : Bool) : Point :=
  if xor ((parity k) && xor (parity l) c) (xor (parity k) b && (parity l))
  then 2 else 0

theorem commutator :
    ∀ k l b c t,
      v k b (v l c t) = v l c (v k b t) + toggle k l b c ∧
      e k b (e l c t) = e l c (e k b t) + toggle k l b c := by decide

def weight (x y z : Bool) : Nat := x.toNat + y.toNat + z.toNat
theorem exactly_one :
    ∀ x y z, (xor (xor x y) z = true ∧ ¬(x ∧ y) ∧ ¬(x ∧ z) ∧ ¬(y ∧ z)) ↔
      weight x y z = 1 := by decide

def form (x y a b : Bool) : Bool := xor (x && b) (y && a)
theorem injectivity_on_triple :
    ∀ x y z a b c, weight x y z = 1 → xor (xor a b) c = false →
      form x y a b = false → form x z a c = false → form y z b c = false →
      a = false ∧ b = false ∧ c = false := by decide

#print axioms incidence
#print axioms endpoints_determine_edge
#print axioms both_bits
#print axioms possible_vertex_images
#print axioms square_condition
#print axioms commutator
#print axioms exactly_one
#print axioms injectivity_on_triple
end Symmetrization.Square
