import Mathlib

/-!
ONL-X1: a candidate Lean 4 / Mathlib formalization of the scalar square-zero
core and the scalar second-order truncated polynomial algebra.
No `sorry` or custom axioms. NOT compiled in the research environment.
This file does not formalize the full ONL axiom set or analytic results.
-/
namespace ONLX1
abbrev Core := ℚ × ℚ

def mul (a b : Core) : Core := (a.1*b.1, a.1*b.2+b.1*a.2)
def one : Core := (1,0)
def zero : Core := (0,0)

theorem mul_assoc (a b c : Core) : mul (mul a b) c = mul a (mul b c) := by
  apply Prod.ext <;> simp [mul] <;> ring

theorem mul_comm (a b : Core) : mul a b = mul b a := by
  apply Prod.ext <;> simp [mul] <;> ring

theorem one_mul (a : Core) : mul one a = a := by
  apply Prod.ext <;> simp [mul, one]

theorem mul_one (a : Core) : mul a one = a := by
  apply Prod.ext <;> simp [mul, one]

theorem sq_zero (u v : ℚ) : mul (0,u) (0,v) = zero := by
  apply Prod.ext <;> simp [mul, zero]

theorem projection_mul (a b : Core) : (mul a b).1 = a.1*b.1 := rfl

def inverse (a : Core) : Core := (a.1⁻¹, -a.2/(a.1*a.1))
theorem mul_inverse (a : Core) (h : a.1 ≠ 0) : mul a (inverse a) = one := by
  apply Prod.ext
  · simp [mul, inverse, one, h]
  · simp only [mul, inverse, one]
    field_simp [h] <;> ring

@[ext] structure Jet2 where
  c0 : ℚ
  c1 : ℚ
  c2 : ℚ

def jmul (a b : Jet2) : Jet2 :=
  ⟨a.c0*b.c0, a.c0*b.c1+a.c1*b.c0,
    a.c0*b.c2+a.c1*b.c1+a.c2*b.c0⟩

theorem jmul_assoc (a b c : Jet2) : jmul (jmul a b) c = jmul a (jmul b c) := by
  ext <;> simp [jmul] <;> ring

-- Projection from degree two to degree one preserves products.
def cut (a : Jet2) : Core := (a.c0,a.c1)
theorem cut_mul (a b : Jet2) : cut (jmul a b) = mul (cut a) (cut b) := rfl
end ONLX1
