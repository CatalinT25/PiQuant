(* pi.ml - a small pi-calculus interpreter in OCaml *)

(* ---------- Utilities & types ---------- *)

(* open Owl *)

module S = Set.Make(String)
open Str
module C = Owl.Dense.Matrix.Z
type name = string

(* Bool syntax and helper functions - for If *)
type bool_env = (string * bool) list

(* ---------- Global classical boolean store ---------- *)

let classical_store : bool_env ref = ref []

let rec lookup_bool x env =
  match env with
  | [] -> None
  | (y,v)::ys -> if x = y then Some v else lookup_bool x ys

type bexp =
  | BVar of string
  | BConst of bool
  | And of bexp * bexp
  | Or  of bexp * bexp
  | Not of bexp

let rec eval_bexp (e : bexp) : bool option =
  match e with
  | BConst b -> Some b
  | BVar x -> lookup_bool x !classical_store
  | And (e1,e2) ->
      (match eval_bexp e1, eval_bexp e2 with
       | Some b1, Some b2 -> Some (b1 && b2)
       | _ -> None)
  | Or (e1,e2) ->
      (match eval_bexp e1, eval_bexp e2 with
       | Some b1, Some b2 -> Some (b1 || b2)
       | _ -> None)
  | Not e ->
      (match eval_bexp e with
       | Some b -> Some (not b)
       | None -> None)


let bit_to_bool = function
  | "0" -> false
  | "1" -> true
  | _ -> failwith "invalid classical bit"

let classical_env : bool_env ref = ref []

let set_store lst =
  classical_store := lst

let set_bool name value =
  classical_store := (name, value) ::
    List.remove_assoc name !classical_store


(* Process syntax (AST) *)
type proc =
  | Nil                        (* 0 *)
  | Out of name * name * C.mat * proc  (* a<b,rho>.P *)
  | Out_classic of name * name * proc (*the classical a<b>.P*)
  | In  of name * string * proc (* a(x).P -- binder is the string *)
  | Par of proc * proc         (* P | Q *)
  | New of string * proc       (* (new x) P *)
  | Rep of proc                (* !P *)
  | H of string * proc         (* Hadamard gate*)
  | X of string * proc         (* X gate*)
  | Y of string * proc         (* Y gate*)
  | Z of string * proc         (* Z gate*)
  | CNOT of string * proc      (* CNOT gate*)
  | SWAP of string * proc      (* SWAP gate*)
  | If of bexp * proc * proc                (* if bexp then p else q *)



(*----------Define the gate matrices:---------*)
let hermitian m = Owl.Dense.Matrix.Z.transpose (Owl.Dense.Matrix.Z.conj m)

let x_mat = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=0.; im=0.}; Complex.{re=1.; im=0.} |];
  [| Complex.{re=1.; im=0.}; Complex.{re=0.; im=0.} |]
|]

let y_mat = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=0.; im=0.}; Complex.{re=0.; im=(-1.)} |];
  [| Complex.{re=0.; im=1.}; Complex.{re=0.; im=0.} |]
|]

let z_mat = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=1.; im=0.}; Complex.{re=0.; im=0.} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=(-1.); im=0.} |]
|]

let inv_sqrt2 = 1. /. Float.sqrt 2.0

let h_mat = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=inv_sqrt2; im=0.}; Complex.{re=inv_sqrt2; im=0.} |];
  [| Complex.{re=inv_sqrt2; im=0.}; Complex.{re=(-1. *. inv_sqrt2); im=0.} |]
|]

let cnot_mat = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=1.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=1.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=1.; im=0.} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=1.; im=0.}; Complex.{re=0.; im=0.} |]
|]

let swap_mat = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=1.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=1.; im=0.}; Complex.{re=0.; im=0.} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=1.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.}; Complex.{re=1.; im=0.} |]
|]

let meas = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=1.; im=0.}; Complex.{re=0.; im=0.} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=0.; im=0.} |]
|]

(*Function for the second component of a list*)
let second_comp lst =
  match lst with
  | _ :: x2 :: _ -> x2
  | [] -> failwith "second_comp_int: empty list"

(*Function for the first component of a list*)
let first_comp lst =
  match lst with
  | x2 :: _ -> x2
  | [] -> failwith "first_comp_int: empty list"

(* Return first two indices option *)
let first_two_indices lst =
  match lst with
  | i::j::_ -> Some (i, j)
  | _ -> None
  
(*Tensor product function:*)

let id2 = C.eye 2

let tensor_c a b =
  let ra, ca = C.shape a in
  let rb, cb = C.shape b in
  let result = C.zeros (ra * rb) (ca * cb) in
  for i = 0 to ra - 1 do
    for j = 0 to ca - 1 do
      let aij = C.get a i j in
      let subblock = C.(aij $* b) in
      C.set_slice
        [ [i * rb; (i + 1) * rb - 1]; [j * cb; (j + 1) * cb - 1] ]
        result
        subblock
    done
  done;
  result

(*Apply Hadamard on a qubit (j) in an n-qubit state; similarly for the other single qubit gates*)
let hadamard_on_qubit n j =
  let op = ref (if j = 0 then h_mat else id2) in
  for i = 1 to n - 1 do
    let next =
      if i = j then h_mat else id2
    in
    op := tensor_c !op next
  done;
  !op

let x_on_qubit n j =
  let op = ref (if j = 0 then x_mat else id2) in
  for i = 1 to n - 1 do
    let next =
      if i = j then x_mat else id2
    in
    op := tensor_c !op next
  done;
  !op

let y_on_qubit n j =
  let op = ref (if j = 0 then y_mat else id2) in
  for i = 1 to n - 1 do
    let next =
      if i = j then h_mat else id2
    in
    op := tensor_c !op next
  done;
  !op

let z_on_qubit n j =
  let op = ref (if j = 0 then z_mat else id2) in
  for i = 1 to n - 1 do
    let next =
      if i = j then z_mat else id2
    in
    op := tensor_c !op next
  done;
  !op

(*SWAP applied at qubits j, j+1*)
let swap_at_qubit n j =
   let op = ref (if j = 0 then swap_mat else id2) in
  for i = 1 to n - 1 do
    let next =
      if i = j then swap_mat else id2
    in
    op := tensor_c !op next
  done;
  !op

(* compute number of qubits n from rho dimension (rho is 2^n x 2^n) *)
let num_qubits_of_rho (rho : C.mat) : int =
  let dim, _ = C.shape rho in
  let rec find k =
    if (1 lsl k) = dim then k else find (k + 1)
  in
  find 0

(* Build a full-system unitary U that places a 2-qubit gate 'twoq' at positions p and p+1.
   Qubit order: left-to-right indices 0 .. n-1. *)
let build_two_qubit_embed (n : int) (p : int) (twoq : C.mat) : C.mat =
  if p < 0 || p > n - 2 then invalid_arg "build_two_qubit_embed: invalid position";
  let u = ref (C.eye 1) in
  let pos = ref 0 in
  while !pos < n do
    if !pos = p then (
      (* place the 2-qubit gate and skip the next logical qubit *)
      u := tensor_c !u twoq;
      pos := !pos + 2
    ) else (
      u := tensor_c !u id2;
      pos := !pos + 1
    )
  done;
  !u

(* apply full-system unitary U to density matrix rho: returns U * rho * U† *)
let apply_unitary_to_rho (u : C.mat) (rho : C.mat) : C.mat =
  let u_dag = C.transpose (C.conj u) in
  let tmp = C.(u *@ rho) in
  C.(tmp *@ u_dag)

(* Main function: apply a 2-qubit CNOT gate on logical qubits (i, j) with j > i,
   using swaps to bring j adjacent to i, apply gate on (i, i+1), then swap back. *)
let cnot_at_qubits (rho : C.mat) (i : int) (j : int) : C.mat =
  if j <= i then invalid_arg "cnot_at_qubits: require j > i";
  let n = num_qubits_of_rho rho in
  if i < 0 || j >= n then invalid_arg "cnot_at_qubits: qubit index out of range";
  (* mutable rho to update in the loops *)
  let rho_ref = ref rho in

  (* Move qubit j down towards i *)
  for k = j downto (i + 1) do
    if k = i + 1 then (
      (* apply CNOT (or any 2-qubit gate; here we use cnot_gate) at (i, i+1) *)
      let u = build_two_qubit_embed n i cnot_mat in
      rho_ref := apply_unitary_to_rho u !rho_ref
    ) else (
      (* swap between (k-1, k) *)
      let p = k - 1 in
      let u = build_two_qubit_embed n p swap_mat in
      rho_ref := apply_unitary_to_rho u !rho_ref
    )
  done;

  (* Move the qubit back to its original position *)
  for k = (i + 2) to j do
    let p = k - 1 in
    let u = build_two_qubit_embed n p swap_mat in
    rho_ref := apply_unitary_to_rho u !rho_ref
  done;

  !rho_ref
  
(* ========================================================== *)
(*     General SWAP between non-adjacent qubits i and j       *)
(* ========================================================== *)

let swap_qubits (rho : C.mat) (i : int) (j : int) : C.mat =
  if j <= i then invalid_arg "swap_qubits: require j > i";
  let n = num_qubits_of_rho rho in
  if i < 0 || j >= n then invalid_arg "swap_qubits: qubit index out of range";

  let rho_ref = ref rho in

  (* Move qubit j leftwards until it's in position i *)
  for k = j downto (i + 1) do
    let u = build_two_qubit_embed n (k - 1) swap_mat in
    rho_ref := apply_unitary_to_rho u !rho_ref
  done;

  (* Move qubit i (which has now been displaced) rightwards to j's old position *)
  for k = (i + 1) to j do
    let u = build_two_qubit_embed n (k - 1) swap_mat in
    rho_ref := apply_unitary_to_rho u !rho_ref
  done;

  !rho_ref
(*=============================================*)

(* ----------------------- measurement ----------------------- *)

(* build embedding of a one-qubit gate 'oneq' at position p (0..n-1) *)
let build_one_qubit_embed (n : int) (p : int) (oneq : C.mat) : C.mat =
  if p < 0 || p > n - 1 then invalid_arg "build_one_qubit_embed: invalid position";
  let u = ref (C.eye 1) in
  for pos = 0 to n - 1 do
    if pos = p then u := tensor_c !u oneq else u := tensor_c !u id2
  done;
  !u
  
(* partial trace over a single qubit (as implemented earlier) *)
let partial_trace (rho : C.mat) (trace_qubit : int) : C.mat =
  let dim, _ = C.shape rho in
  let n =
    let rec find k = if (1 lsl k) = dim then k else find (k + 1) in
    find 0
  in
  if trace_qubit < 0 || trace_qubit >= n then invalid_arg "partial_trace: qubit index out of range";
  let dim_out = 1 lsl (n - 1) in
  let rho_out = C.zeros dim_out dim_out in
  for a = 0 to dim_out - 1 do
    for b = 0 to dim_out - 1 do
      let sum = ref Complex.zero in
      for traced = 0 to 1 do
        let insert_bit x =
          let lower_mask = (1 lsl trace_qubit) - 1 in
          let lower = x land lower_mask in
          let upper = x lsr trace_qubit in
          (upper lsl (trace_qubit + 1)) lor (traced lsl trace_qubit) lor lower
        in
        let ai = insert_bit a in
        let bi = insert_bit b in
        sum := Complex.add !sum (C.get rho ai bi)
      done;
      C.set rho_out a b !sum
    done
  done;
  rho_out

(* Measure qubit i (logical index i) in the computational basis outcome |0><0|.
   Steps:
     - move qubit i to top (position 0) by successive SWAPs: for k = i downto 1 apply SWAP(k-1,k)
     - compute P_full = (|0><0| on pos 0) tensor I
     - p = Tr(P_full * rho_moved)
     - post = (P_full * rho_moved * P_full) / p   (if p > 0)
     - reduced = partial_trace post over qubit 0 (the measured qubit)
   Returns: (p : float, reduced_rho : M.mat)
   Similar for the |1><1| case
*)
let measure_qubit_zero_projector (rho : C.mat) (i : int) : float * C.mat =
  (* sanity checks and helpers *)
  let n = num_qubits_of_rho rho in
  if i < 0 || i >= n then invalid_arg "measure_qubit_zero_projector: qubit index out of range";

  (* 1) move qubit i to top (pos 0) by swapping with left neighbours *)
  let rho_moved = ref rho in
  
  for k = i downto 1 do
    let p = k - 1 in
    let u_swap = build_two_qubit_embed n p swap_mat in
    rho_moved := apply_unitary_to_rho u_swap !rho_moved
  done;

  (* 2) build P = |0><0| on one qubit and embed at pos 0 *)
  let p00 = C.of_arrays [| [| Complex.one; Complex.zero |]; [| Complex.zero; Complex.zero |] |] in
  let proj_full = build_one_qubit_embed n 0 p00 in

  (* 3) probability p = Tr(proj_full * rho_moved) *)
  let prod = C.(proj_full *@ !rho_moved) in
  let p_complex = C.trace prod in
  let p_real = p_complex.Complex.re in

  if p_real <= 0. then
    (* outcome has zero probability: return p and a zero-sized consistent reduced state *)
    let dim_out = 1 lsl (n - 1) in
    (0., C.zeros dim_out dim_out)
  else
    begin
      (* 4) post-measurement (unnormalized): P rho P *)
      let post_unnorm = C.(proj_full *@ !rho_moved *@ proj_full) in
      (* normalize by p (as complex scalar) *)
      let post = C.(post_unnorm /$ p_complex) in

      (* 5) reduced density matrix = partial trace over the measured qubit (now at pos 0) *)
      let reduced = partial_trace post 0 in

      (p_real, reduced)
    end

(*Analogous for the |1><1| case: *)    
let measure_qubit_one_projector (rho : C.mat) (i : int)
  : float * C.mat =
  let n = num_qubits_of_rho rho in

  (* move qubit i to position 0 *)
  let rho_moved = ref rho in
  for k = i downto 1 do
    let u = build_two_qubit_embed n (k-1) swap_mat in
    rho_moved := apply_unitary_to_rho u !rho_moved
  done;

  (* |1><1| projector *)
  let p11 =
    C.of_arrays
      [| [| Complex.zero; Complex.zero |];
         [| Complex.zero; Complex.one  |] |]
  in
  let proj = build_one_qubit_embed n 0 p11 in

  let prod = C.(proj *@ !rho_moved) in
  let p1c = C.trace prod in
  let p1 = p1c.Complex.re in

  if p1 <= 0. then
    let dim = 1 lsl (n-1) in
    (0., C.zeros dim dim)
  else
    let post = C.(proj *@ !rho_moved *@ proj /$ p1c) in
    let reduced = partial_trace post 0 in
    (p1, reduced)

  
(*Channel name splitting function:*)
(* split a string into ["a1"; "x34"; ...] *)
let split_alpha_num s =
  let re = regexp "[a-zA-Z]+[0-9]+" in
  let rec aux pos acc =
    if string_match re s pos then
      let m = matched_string s in
      let next_pos = match_end () in
      aux next_pos (m :: acc)
    else List.rev acc
  in
  aux 0 []

(*In case List.find is not available:*)
let find_index p lst =
  let rec aux i = function
    | [] -> None
    | x :: xs -> if p x then Some i else aux (i + 1) xs
  in
  aux 0 lst

(* find indices of tokens in s2 that appear in s1 *)
let positions_in_s1 s1 s2 =
  let tokens1 = split_alpha_num s1 in
  let tokens2 = split_alpha_num s2 in
  List.filter_map
    (fun tok2 ->
       match find_index ((=) tok2) tokens1 with
       | Some idx -> Some idx
       | None -> None)
    tokens2

(* ---------- Fresh name generator ---------- *)

let counter = ref 0
let fresh base =
  incr counter;
  base ^ "_" ^ string_of_int !counter

(*---- Matrix printing function ----*)
let to_string_complex_matrix (m : Owl.Dense.Matrix.Z.mat) : string =
  let rows = Owl.Dense.Matrix.Z.row_num m in
  let cols = Owl.Dense.Matrix.Z.col_num m in
  let buf = Buffer.create 128 in
  for i = 0 to rows - 1 do
    for j = 0 to cols - 1 do
      let c = Owl.Dense.Matrix.Z.get m i j in
      (* Print in the form a+bi, handle negative imaginary part *)
      if c.Complex.im >= 0. then
        Buffer.add_string buf (Printf.sprintf "%g+%gi " c.Complex.re c.Complex.im)
      else
        Buffer.add_string buf (Printf.sprintf "%g%gi " c.Complex.re c.Complex.im)
    done;
    Buffer.add_char buf '\n'
  done;
  Buffer.contents buf


(* ---------- Pretty printing ---------- *)

let rec string_of_bexp e =
  match e with
  | BConst true  -> "true"
  | BConst false -> "false"
  | BVar x -> x
  | And (e1, e2) ->
      "(" ^ string_of_bexp e1 ^ " && " ^ string_of_bexp e2 ^ ")"
  | Or (e1, e2) ->
      "(" ^ string_of_bexp e1 ^ " || " ^ string_of_bexp e2 ^ ")"
  | Not e ->
      "!" ^ string_of_bexp e

let rec string_of_proc p =
  let par a b = "(" ^ a ^ " | " ^ b ^ ")" in
  match p with
  | Nil -> "0"
  | Out(a,b,rho,p') ->
      a ^ "<" ^ b ^ "," ^ to_string_complex_matrix rho ^ ">." ^ string_of_proc p'
  | In(a,x, p') ->
      a ^ "(" ^ x ^ ")." ^ string_of_proc p'
  | Par(p1,p2) ->
      par (string_of_proc p1) (string_of_proc p2)
  | New(x,p') ->
      "(new " ^ x ^ ") " ^ string_of_proc p'
  | Rep p' ->
      "!" ^ string_of_proc p'
  | H(a,p) ->
      "H[" ^ a ^ "]." ^ string_of_proc p
  | X(a,p) ->
      "X[" ^ a ^ "]." ^ string_of_proc p
  | Y(a,p) ->
      "Y[" ^ a ^ "]." ^ string_of_proc p
  | Z(a,p) ->
      "Z[" ^ a ^ "]." ^ string_of_proc p
  | CNOT(a,p) -> 
      "CNOT[" ^ a ^ "]." ^ string_of_proc p
  | SWAP(a,p) ->
      "SWAP[" ^ a ^ "]." ^ string_of_proc p
  | Out_classic(a,b,p') ->
       a ^ "<" ^ b ^ ">." ^ string_of_proc p'
  | If (e, p1, p2) ->
      "if " ^ string_of_bexp e
      ^ " then " ^ string_of_proc p1
      ^ " else " ^ string_of_proc p2

(* ---------- Free names ---------- *)

(*let rec free_names p =
  match p with
  | Nil -> S.empty
  | Out(a,b,rho,p') -> S.(empty |> add a |> add b |> add (to_string_complex_matrix rho) |> union (free_names p'))
  | In(a,x,p') -> S.(empty |> add a |> union (remove x (free_names p')))
  | Par(p1,p2) -> S.union (free_names p1) (free_names p2)
  | New(x,p') -> S.remove x (free_names p')
  | Rep p' -> free_names p'*)

(* ---------- Capture-avoiding substitution: [x -> n]p ---------- *)
(* substitute name `n` for free occurrences of name `x` in process `p` *)

let rec subst (x : string) (n : name) (p : proc) : proc =
  match p with
  | Nil -> Nil
  | Out(a,b, rho, p') ->
      let a' = if a = x then n else a in
      let b' = if b = x then n else b in
      Out(a', b', rho, subst x n p')
  | In(a, y, p') ->
      let a' = if a = x then n else a in
      (* y is a binder for p'. If y = x then occurrences of x inside p' are bound,
         so we must NOT substitute under that binder. *)
      if y = x then
        In(a', y, p')                (* no substitution under binder y = x *)
      else
        (* If y occurs free in the substituting name n, substituting n for x
           could capture y. To avoid capture we alpha-rename y to fresh y'. *)
        (* let n_free_contains_y = (S.mem y (S.singleton n)) in *)
        (* But since our names are strings and n is a single name,
           capture only occurs if y = n. We'll handle the general case: *)
        if y = n then
          let y' = fresh y in
          let p_renamed = alpha_rename y y' p' in
          In(a', y',  subst x n p_renamed)
        else
          In(a', y,  subst x n p')
  | Par(p1,p2) -> Par(subst x n p1, subst x n p2)
  | New(y, p') ->
      if y = x then
        New(y, p')   (* x is bound here; stop substitution under this binder *)
      else if y = n then
        (* same capture concern: alpha-rename binder y to avoid capture *)
        let y' = fresh y in
        let p_renamed = alpha_rename y y' p' in
        New(y', subst x n p_renamed)
      else
        New(y, subst x n p')
  | Rep p' -> Rep (subst x n p')

(* ---------- Alpha-renaming: replace binder old_name -> new_name in p ---------- *)
and alpha_rename (old_name : string) (new_name : string) (p : proc) : proc =
  match p with
  | Nil -> Nil
  | Out(a,b,rho, p') ->
      let a' = if a = old_name then new_name else a in
      let b' = if b = old_name then new_name else b in
      Out(a', b', rho, alpha_rename old_name new_name p')
  | In(a, y, p') ->
      let a' = if a = old_name then new_name else a in
      if y = old_name then
        In(a', new_name, alpha_rename old_name new_name p')
      else
        In(a', y, alpha_rename old_name new_name p')
  | Par(p1,p2) -> Par(alpha_rename old_name new_name p1, alpha_rename old_name new_name p2)
  | New(y, p') ->
      if y = old_name then
        New(new_name, alpha_rename old_name new_name p')
      else
        New(y, alpha_rename old_name new_name p')
  | Rep p' -> Rep (alpha_rename old_name new_name p')

(* ---------- Helpers: flatten / rebuild parallel composition ---------- *)

let rec flatten_par p =
  match p with
  | Par(p1,p2) -> (flatten_par p1) @ (flatten_par p2)
  | Nil -> []
  | other -> [other]

let rec rebuild_par = function
  | [] -> Nil
  | [p] -> p
  | p::ps -> Par(p, rebuild_par ps)

(* Remove nils in a parallel list *)
let compact_par ps = List.filter (fun p -> p <> Nil) ps

(* Helpers for x1<>|gate1.gate2..|x2<>|gate3.gate4... *)

let indices_for_two_qubit_gate chan qs =
  let pos_list = positions_in_s1 chan qs in
  first_two_indices pos_list

(*let rec apply_local_gates chan rho p =
  match p with
  | H (x, p') when positions_in_s1 chan x <> [] ->
      let pos = List.hd (positions_in_s1 chan x) in
      let n = List.length (split_alpha_num chan) in
      let u = hadamard_on_qubit n pos in
      let rho' = C.(u *@ rho *@ hermitian u) in
      apply_local_gates chan rho' p'

  | X (x, p') when positions_in_s1 chan x <> [] ->
      let pos = List.hd (positions_in_s1 chan x) in
      let n = List.length (split_alpha_num chan) in
      let u = x_on_qubit n pos in
      let rho' = C.(u *@ rho *@ hermitian u) in
      apply_local_gates chan rho' p'

  | Y (x, p') when positions_in_s1 chan x <> [] ->
      let pos = List.hd (positions_in_s1 chan x) in
      let n = List.length (split_alpha_num chan) in
      let u = y_on_qubit n pos in
      let rho' = C.(u *@ rho *@ hermitian u) in
      apply_local_gates chan rho' p'

  | Z (x, p') when positions_in_s1 chan x <> [] ->
      let pos = List.hd (positions_in_s1 chan x) in
      let n = List.length (split_alpha_num chan) in
      let u = z_on_qubit n pos in
      let rho' = C.(u *@ rho *@ hermitian u) in
      apply_local_gates chan rho' p'
      
   | CNOT (qs, p') ->
      begin match indices_for_two_qubit_gate chan qs with
      | Some (i, j) ->
          let n = num_qubits_of_rho rho in
          let u = build_two_qubit_embed n i cnot_mat in
          apply_local_gates chan (apply_unitary_to_rho u rho) p'
      | None ->
          (rho, p)   (* cannot apply yet *)
      end

  | SWAP (qs, p') ->
      begin match indices_for_two_qubit_gate chan qs with
      | Some (i, j) ->
          let rho' = swap_qubits rho i j in
          apply_local_gates chan rho' p'
      | None ->
          (rho, p)
      end

  | _ -> (rho, p)
*)

let merge_outs
    (a1, x1, rho1)
    (a2, x2, rho2)
    cont =
  let a = a1 ^ a2 in
  let x = x1 ^ "," ^ x2 in
  let rho = tensor_c rho1 rho2 in
  Out (a, x, rho, cont)


let gate_targets_channel chan = function
  | H (x, _) | X (x, _) | Y (x, _) | Z (x, _)
  | CNOT (x, _) | SWAP (x, _) ->
      positions_in_s1 chan x <> []
  | _ -> false

let has_pending_local_gate chan ps =
  List.exists (gate_targets_channel chan) ps



(* ---------- One-step reduction ---------- *)

let try_comm_in_list ps =
  let n = List.length ps in

  let build_rest skip1 skip2 =
    let rec aux k acc =
      if k >= n then List.rev acc
      else if k = skip1 || k = skip2 then aux (k+1) acc
      else aux (k+1) (List.nth ps k :: acc)
    in
    aux 0 []
  in

  (* ---------- Phase 1: apply local gates ---------- *)

  let rec try_local_gates i =
    if i >= n then None
    else
      let pi = List.nth ps i in
      let rec try_with_out j =
        if j >= n then try_local_gates (i+1)
        else if i = j then try_with_out (j+1)
        else
          let pj = List.nth ps j in
          match (pi, pj) with
          | (Out (a,b,rho,_), gate)
            when gate_targets_channel a gate ->
              begin match gate with
              | H (x, pcont) ->
                  let pos = List.hd (positions_in_s1 a x) in
                  let n = List.length (split_alpha_num a) in
                  let u = hadamard_on_qubit n pos in
                  let rho' = C.(u *@ rho *@ hermitian u) in
                  Some (rebuild_par
                    (compact_par
                      (Out(a,b,rho',Nil) :: pcont :: build_rest i j)))

              | X (x, pcont) ->
                  let pos = List.hd (positions_in_s1 a x) in
                  let n = List.length (split_alpha_num a) in
                  let u = x_on_qubit n pos in
                  let rho' = C.(u *@ rho *@ hermitian u) in
                  Some (rebuild_par
                    (compact_par
                      (Out(a,b,rho',Nil) :: pcont :: build_rest i j)))

              | Y (x, pcont) ->
                  let pos = List.hd (positions_in_s1 a x) in
                  let n = List.length (split_alpha_num a) in
                  let u = y_on_qubit n pos in
                  let rho' = C.(u *@ rho *@ hermitian u) in
                  Some (rebuild_par
                    (compact_par
                      (Out(a,b,rho',Nil) :: pcont :: build_rest i j)))

              | Z (x, pcont) ->
                  let pos = List.hd (positions_in_s1 a x) in
                  let n = List.length (split_alpha_num a) in
                  let u = z_on_qubit n pos in
                  let rho' = C.(u *@ rho *@ hermitian u) in
                  Some (rebuild_par
                    (compact_par
                      (Out(a,b,rho',Nil) :: pcont :: build_rest i j)))

              | CNOT (qs, pcont) ->
                  begin match indices_for_two_qubit_gate a qs with
                  | Some (i1, i2) ->
                      let rho' = cnot_at_qubits rho i1 i2 in
                      Some (rebuild_par
                        (compact_par
                          (Out(a,b,rho',Nil) :: pcont :: build_rest i j)))
                  | None -> try_with_out (j+1)
                  end

              | SWAP (qs, pcont) ->
                  begin match indices_for_two_qubit_gate a qs with
                  | Some (i1, i2) ->
                      let rho' = swap_qubits rho i1 i2 in
                      Some (rebuild_par
                        (compact_par
                          (Out(a,b,rho',Nil) :: pcont :: build_rest i j)))
                  | None -> try_with_out (j+1)
                  end

              | _ -> try_with_out (j+1)
              end
          | _ -> try_with_out (j+1)
      in
      try_with_out 0
  in

  match try_local_gates 0 with
  | Some p -> Some p
  | None ->

  (* ---------- Phase 2: merge Outs ONLY if safe ---------- *)

  let rec try_merge i =
    if i >= n then None
    else
      let pi = List.nth ps i in
      let rec try_j j =
        if j >= n then try_merge (i+1)
        else if i = j then try_j (j+1)
        else
          let pj = List.nth ps j in
          match (pi, pj) with
          | (Out (a1,x1,rho1,Nil), Out (a2,x2,rho2,Nil))
            when not (has_pending_local_gate a1 ps
                   || has_pending_local_gate a2 ps) ->
              let merged =
                merge_outs (a1,x1,rho1) (a2,x2,rho2) Nil
              in
              Some (rebuild_par
                (compact_par (merged :: build_rest i j)))

          | _ -> try_j (j+1)
      in
      try_j 0
  in
  try_merge 0


(* Try to perform one communication between processes in a parallel list.
   Returns Some new_process or None. 
let try_comm_in_list ps =
  let n = List.length ps in

  (* build the list of remaining processes, skipping indices i and j *)
  let build_rest skip1 skip2 =
    let rec aux k acc =
      if k >= n then List.rev acc
      else if k = skip1 || k = skip2 then aux (k+1) acc
      else aux (k+1) (List.nth ps k :: acc)
    in
    aux 0 []
  in

  (* scan pairs (i,j) looking for matching Out/In  *)
  let rec loop_i i =
    if i >= n then None
    else
      let pi = List.nth ps i in
      let rec loop_j j =
        if j >= n then loop_i (i+1)
        else if j = i then loop_j (j+1)
        else
          let pj = List.nth ps j in
          match (pi, pj) with    
          | (Out (a1, x1, rho1, Nil), Out (a2, x2, rho2, p2)) ->
              let rho1', p1' = apply_local_gates a1 rho1 Nil in
              let rho2', p2' = apply_local_gates a2 rho2 p2 in
              Some
               (rebuild_par
                 (compact_par
                   (merge_outs
                     (a1, x1, rho1')
                     (a2, x2, rho2')
                      p2'
                      :: build_rest i j)))
                      
          | (Out (a1, x1, rho1, p1), Out (a2, x2, rho2, Nil)) ->
              let rho1', p1' = apply_local_gates a1 rho1 p1 in
              let rho2', p2' = apply_local_gates a2 rho2 Nil in
              Some
               (rebuild_par
                 (compact_par
                   (merge_outs
                     (a1, x1, rho1')
                     (a2, x2, rho2')
                       p1'
                       :: build_rest i j)))

      
          | (Out(a, b, rho, _),H(x, pcont)) ->
              let pos = List.hd (positions_in_s1 a x) in
              let n = List.length (split_alpha_num a) in
              let u = hadamard_on_qubit n pos in
              let rho' = C.(u *@ rho *@ hermitian u) in
              Some (
                    rebuild_par
                      (compact_par
                        (Out(a,b,rho', Nil) :: pcont :: build_rest i j))
                    )

              
          | (Out(a, b, rho, _),X(x, pcont)) ->
              let pos = List.hd (positions_in_s1 a x) in
              let n = List.length (split_alpha_num a) in
              let u = x_on_qubit n pos in
              let rho' = C.(u *@ rho *@ hermitian u) in
              Some (
                    rebuild_par
                      (compact_par
                        (Out(a,b,rho', Nil) :: pcont :: build_rest i j))
                    )
              
          | (Out(a, b, rho, _),Y(x, pcont)) ->
              let pos = List.hd (positions_in_s1 a x) in
              let n = List.length (split_alpha_num a) in
              let u = y_on_qubit n pos in
              let rho' = C.(u *@ rho *@ hermitian u) in
              Some (
                    rebuild_par
                      (compact_par
                        (Out(a,b,rho', Nil) :: pcont :: build_rest i j))
                    )
               
          | (Out(a, b, rho, _),Z(x, pcont)) ->
              let pos = List.hd (positions_in_s1 a x) in
              let n = List.length (split_alpha_num a) in
              let u = z_on_qubit n pos in
              let rho' = C.(u *@ rho *@ hermitian u) in
              Some (
                    rebuild_par
                      (compact_par
                        (Out(a,b,rho', Nil) :: pcont :: build_rest i j))
                    )
               
          | (Out(a, b, rho, _),SWAP(x,pcont)) ->
              let pos_list = positions_in_s1 a x in
              (match pos_list with
               | [i; j] ->
                 let rho' =
                   if i < j then swap_qubits rho i j
                    else swap_qubits rho j i
                   in
                 Some (
                  rebuild_par
                    (compact_par
                      (Out(a,b,rho', Nil) :: pcont :: build_rest i j))
                     ) )
               
          

          | (Out(a, b, rho, _),CNOT(x,pcont)) ->
             let pos_list = positions_in_s1 a x in
              (match first_two_indices pos_list with
               | Some (i1, i2) ->
                   let n_qubits = List.length (split_alpha_num a) in
                   let rho' = cnot_at_qubits rho i1 i2 in
                   Some (
                    rebuild_par
                      (compact_par
                        (Out(a,b,rho', Nil) :: pcont :: build_rest i j))
                    ) )
               
               
          | (Rep (Out_classic (a, v, pout)), In (a2, x, pin))
              when a = a2 ->
                 let rest = build_rest i j in
                 let pin' = subst x v pin in
                 Some
                   (rebuild_par
                      (compact_par
                         (Rep (Out_classic (a, v, pout)) :: pin' :: rest)))
          | (In (a2, x, pin), Rep (Out_classic (a, v, pout)))
             when a = a2 ->
                 let rest = build_rest i j in
                 let pin' = subst x v pin in
                 Some
                  (rebuild_par
                     (compact_par
                        (Rep (Out_classic (a, v, pout)) :: pin' :: rest)))
          | _ ->
              loop_j (j+1)
      in
      loop_j 0
  in
  loop_i 0
*)


(* --- try_comm_split_in_list: Out-In split producing weighted successors --- *)
(* Returns Some [(p0, prob0); (p1, prob1)] when a matching Out(a,b,rho, pout) & In(a,x,Pin)
   is found. The replacement process for each branch is Rep(Out_classic(a,"0", pout)) or Rep(Out_classic(a,"1",pout))
   inserted in place of the original pair. The two probabilities are computed
   from the matrix rho  *)
let remove_qubit_from_channel a q =
  split_alpha_num a
  |> List.filter (fun t -> t <> q)
  |> String.concat ""
  
let try_comm_split_in_list (ps : proc list) : (proc * float) list option =
  let n = List.length ps in

  let build_rest skip1 skip2 =
    let rec aux k acc =
      if k >= n then List.rev acc
      else if k = skip1 || k = skip2 then aux (k+1) acc
      else aux (k+1) (List.nth ps k :: acc)
    in aux 0 []
  in

  let rec loop_i i =
    if i >= n then None
    else
      let pi = List.nth ps i in
      let rec loop_j j =
        if j >= n then loop_i (i+1)
        else if j = i then loop_j (j+1)
        else
          let pj = List.nth ps j in
          match (pi, pj) with
          | (Out(a, b, rho, pout), In(a2, x, pin))
            when positions_in_s1 a a2 <> [] ->

              let idx = List.hd (positions_in_s1 a a2) in
              let qubit = a2 in

              let (p0, rho0) = measure_qubit_zero_projector rho idx in
              let (p1, rho1) = measure_qubit_one_projector  rho idx in

              let a_rem = remove_qubit_from_channel a qubit in
              let rest = build_rest i j in

              let mk_branch bit prob rho_red =
                if prob <= 0. then None
                else
                  let quantum =
                    if a_rem = "" then []
                    else [Out(a_rem, b, rho_red, pout)]
                  in
                  let classical =
                    Rep (Out_classic (qubit, bit, Nil))
                  in
                  let proc =
                    rebuild_par
                      (compact_par
                         (classical
                          :: quantum
                          @ subst x bit pin
                          :: rest))
                  in
                  Some (proc, prob)
              in

              let branches =
                List.filter_map Fun.id
                  [ mk_branch "0" p0 rho0
                  ; mk_branch "1" p1 rho1 ]
              in

              Some branches

          | _ -> loop_j (j+1)
      in
      loop_j 0
  in
  loop_i 0



(* one-step reduction: returns Some p' if p -> p' in one step, else None *)
let rec step (p : proc) : proc option =
  match p with
  | Nil -> None
  | Out(_,_,_,_) -> None
  | In(_,_,_) -> None
  | Par(_,_) ->
      let parts = flatten_par p |> compact_par in
      (* first, try a communication among the parallel components *)
      (match try_comm_in_list parts with
       | Some p' -> Some p'
       | None ->
           (* otherwise try to reduce inside components (left-to-right) *)
           let rec reduce_list acc = function
             | [] -> None
             | q::qs ->
                 match step q with
                 | Some q' ->
                     (* replace q by q' and rebuild *)
                     let new_parts = List.rev_append acc (q' :: qs) in
                     Some (rebuild_par (compact_par new_parts))
                 | None -> reduce_list (q::acc) qs
           in
           reduce_list [] parts)
  | New (x, p') ->
      (match step p' with
       | Some p'' -> Some (New (x, p''))
       | None -> None)
  | Rep _ ->
      None

(* --- step_choices returns a list of (proc * probability) successors --- *)
(* For deterministic/unweighted steps we use probability = 1.0 *)
(*let rec step_choices (p : proc) : (proc * float) list =
  match p with
  | Nil -> []
  | Out(_,_,_,_) -> []
  | Out_classic(_,_,_) -> []
  | In(_,_,_) -> []
  (*| MatProc(_,_,_) -> []     by itself doesn't reduce unless paired *)
  | H(_) -> []
  | X(_) -> []
  | Y(_) -> []
  | Z(_) -> []
  | CNOT(_) -> []
  | SWAP(_) -> []
  |If (cond, p_then, p_else) ->
      (* deterministic one-step: evaluate guard and pick branch *)
      if cond then [ (p_then, 1.0) ] else [ (p_else, 1.0) ]
  | Par(_,_) ->
      let parts = flatten_par p |> compact_par in
      (* 1) special split-communication (returns two weighted alternatives) *)
      (match try_comm_split_in_list parts with
       | Some branches -> branches
       | None ->
           (* 2) normal single communication or MatProc multiplication *)
           (match try_comm_in_list parts with
            | Some p' -> [ (p', 1.0) ]
            | None ->
                (* 3) otherwise, collect inner component choices *)
                let rec collect acc_prefix = function
                  | [] -> []
                  | q::qs ->
                      let inner = step_choices q in
                      let this_results =
                        List.map (fun (q', prob) ->
                          (rebuild_par (compact_par (List.rev_append acc_prefix (q' :: qs))), prob)
                        ) inner
                      in
                      this_results @ (collect (q::acc_prefix) qs)
                in
                collect [] parts))
  | New (x, p') ->
      List.map (fun (p'', prob) -> (New (x, p''), prob)) (step_choices p')
  | Rep p' ->
      (* deterministic unfolding *)
      [ (Par (p', Rep p'), 1.0) ]
*)
let rec step_choices (p : proc) : (proc * float) list =
  match p with
  | Nil -> []
  | Out(_,_,_,_) -> []
  | Out_classic(_,_,_) -> []
  | In(_,_,_) -> []
  | H(_) -> []
  | X(_) -> []
  | Y(_) -> []
  | Z(_) -> []
  | CNOT(_) -> []
  | SWAP(_) -> [] 

  | If (cond, p_then, p_else) ->
      (match eval_bexp cond with
     | Some true  -> [ (p_then, 1.0) ]
     | Some false -> [ (p_else, 1.0) ]
     | None -> [])

  | Par(_,_) ->
      let parts = compact_par (flatten_par p) in

    (* 1) gates / deterministic evolution *)
    (match try_comm_in_list parts with
     | Some p' -> [ (p', 1.0) ]
     | None ->

    (* 2) measurement *)
    match try_comm_split_in_list parts with
    | Some branches -> branches
    | None ->

    (* 3) interleaving *)
    let rec collect acc = function
      | [] -> []
      | q :: qs ->
          let inner = step_choices q in
          let lifted =
            List.map
              (fun (q', prob) ->
                 ( rebuild_par
                     (compact_par (List.rev_append acc (q' :: qs))),
                   prob ))
              inner
          in
          lifted @ collect (q :: acc) qs
    in
    collect [] parts)


  | New (x, p') ->
      List.map (fun (p'', prob) -> (New (x, p''), prob)) (step_choices p')

  | Rep _ ->
      []
(* ---------- Multi-step reduction (with limit) ---------- *)

(*let rec multi_step ?(limit=100) p =
  if limit <= 0 then p
  else
    match step p with
    | None -> p
    | Some p' -> multi_step ~limit:(limit-1) p'*)

(* ---------- Examples / driver ---------- *)



(*let run_steps ?(max_steps=10) p =
  let rec aux n q =
    if n > max_steps then ()
    else (
      Printf.printf "Step %d: %s\n%!" n (string_of_proc q);
      match step_choices q with
      | [] ->
          Printf.printf "No more reductions.\n%!"
      | choices ->
          List.iteri (fun i (p', prob) ->
            Printf.printf "  Choice %d (prob=%.3f): %s\n%!" i prob (string_of_proc p')
          ) choices;
          (* For simplicity, just pick the first choice for continuation *)
          let (next_proc, _) = first_comp choices in
          aux (n+1) next_proc
    )
  in
  aux 0 p *)

let run_all_branches p =
  let rec explore prob_so_far proc =
    Printf.printf "Process (cumulative prob = %.5f): %s\n%!"
      prob_so_far
      (string_of_proc proc);

    match step_choices proc with
    | [] ->
        Printf.printf "No further reductions.\n%!"
    | choices ->
        List.iteri
          (fun i (p', prob) ->
             Printf.printf "Branch %d:\n%!" i;
             explore (prob_so_far *. prob) p')
          choices
  in
  explore 1.0 p
(* Example 1:
   a<b>.0 | a(x).x<c>.0
   After communication: 0 | b<c>.0  => b<c>.0
*)

let m = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=1.; im=2.}; Complex.{re=3.; im=(-4.)} |];
  [| Complex.{re=5.; im=6.}; Complex.{re=7.; im=8.} |]
|]

let mat_st_one = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=0.; im=0.}; Complex.{re=0.; im=(0.)} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=1.; im=0.} |]
|]




(*==============================*)
(*===Parser code below==========*)
(*==============================*)



(* Parse complex number strings like "1+2i", "3-4i", "2" *)
let parse_complex s =
  let s = String.trim s in
  let s = String.map (function 'i' -> ' ' | c -> c) s |> String.trim in
  let re, im =
    try
      if String.contains s '+' then
        let parts = String.split_on_char '+' s in
        float_of_string (List.nth parts 0),
        float_of_string (List.nth parts 1)
      else if String.contains s '-' then
        (* handle minus case carefully, skipping leading '-' *)
        let idx = String.index_from s 1 '-' in
        let re = float_of_string (String.sub s 0 idx) in
        let im = float_of_string (String.sub s idx (String.length s - idx)) in
        re, im
      else (float_of_string s, 0.)
    with _ -> (float_of_string s, 0.)
  in
  { Complex.re = re; im = im }

(* Parse any square matrix of complex numbers *)
let parse_matrix (s : string) : C.mat =
  let rows =
    s
    |> String.split_on_char '\n'
    |> List.map String.trim
    |> List.filter (fun l -> l <> "")
  in
  let arr =
    Array.of_list (
      List.map (fun row ->
        row
        |> String.split_on_char ' '
        |> List.filter (fun x -> x <> "")
        |> List.map parse_complex
        |> Array.of_list
      ) rows
    )
  in
  let n = Array.length arr in
  if n = 0 || Array.exists (fun r -> Array.length r <> n) arr then
    failwith "Matrix must be square and nonempty";
  C.of_arrays arr
      
(* helper: extract content inside first [...] and the rest after the bracket *)
let extract_bracket_content s =
  try
    let l = String.index s '[' in
    let r = String.index_from s l ']' in
    let inside = String.sub s (l+1) (r - l - 1) in
    let rest = String.sub s (r+1) (String.length s - (r+1)) in
    (inside, rest)
  with _ -> failwith ("extract_bracket_content failed on: " ^ s)

(* parse a gate content string into a list of target names
   Accepts "x1" -> ["x1"], "x1,x3" -> ["x1";"x3"], "x1x3" -> ["x1";"x3"] *)
let parse_gate_targets content =
  let content = String.trim content in
  if content = "" then [] else
  (* try comma split first *)
  let parts = Str.split (Str.regexp "[,]") content |> List.map String.trim |> List.filter (fun x -> x <> "") in
  if List.length parts > 1 then parts
  else
    (* no commas -> try split_alpha_num to find tokens like x1 x2 *)
    let tokens = split_alpha_num content in
    if tokens = [] then [content] else tokens
    
(* ----------Parser for boolean expressions ----------------*)
let rec strip_parens s =
  let s = String.trim s in
  if String.length s >= 2 && s.[0] = '(' && s.[String.length s - 1] = ')' then
    strip_parens (String.sub s 1 (String.length s - 2))
  else s
  
let rec parse_bexp (s : string) : bexp =
  let s = strip_parens s |> String.trim in

  (* constants *)
  if s = "true" then BConst true
  else if s = "false" then BConst false

  (* NOT *)
  else if String.length s >= 3 && String.sub s 0 3 = "NOT" then
    let rest = String.sub s 3 (String.length s - 3) in
    Not (parse_bexp rest)

  (* AND *)
  else if Str.string_match (Str.regexp ".* AND .*") s 0 then
    let parts = Str.split (Str.regexp " AND ") s in
    (match parts with
     | [l; r] -> And (parse_bexp l, parse_bexp r)
     | _ -> failwith ("Malformed AND expression: " ^ s))

  (* OR *)
  else if Str.string_match (Str.regexp ".* OR .*") s 0 then
    let parts = Str.split (Str.regexp " OR ") s in
    (match parts with
     | [l; r] -> Or (parse_bexp l, parse_bexp r)
     | _ -> failwith ("Malformed OR expression: " ^ s))

  (* variable *)
  else
    BVar s
    
(*helper to split then/else: *)
let split_if s =
  try
    let s = String.trim s in
    if String.sub s 0 2 <> "If" then raise Not_found;

    let after_if = String.sub s 2 (String.length s - 2) |> String.trim in

    let then_idx = Str.search_forward (Str.regexp " then ") after_if 0 in
    let else_idx = Str.search_forward (Str.regexp " else ") after_if then_idx in

    let cond =
      String.sub after_if 0 then_idx |> String.trim
    in
    let then_part =
      String.sub after_if (then_idx + 6) (else_idx - (then_idx + 6))
      |> String.trim
    in
    let else_part =
      String.sub after_if (else_idx + 6)
        (String.length after_if - (else_idx + 6))
      |> String.trim
    in
    (cond, then_part, else_part)
  with _ ->
    failwith ("Malformed If expression: " ^ s)
    
(* ---------------- Parser for input format ---------------- *)

(* parse a complex matrix block that may span multiple lines.
   The matrix block is expected between the comma after payload name and the closing '>'. *)
(* We provide a helper that extracts the substring between the comma following the payload
   and the matching '>' and returns the matrix text and the remainder after '>'. *)

let extract_matrix_block (s : string) : (string * string) =
  (* find first '<' and the comma after the payload name, then the matching '>' *)
  try
    let lt = String.index s '<' in
    let gt = String.index_from s lt '>' in
    (* we expect payload and matrix like: <payload, ...matrix...> .continuation *)
    let comma = String.index_from s lt ',' in
    let mat_start = comma + 1 in
    let mat_text = String.sub s mat_start (gt - mat_start) in
    let rest = String.sub s (gt + 1) (String.length s - (gt + 1)) in
    (mat_text, rest)
  with _ -> failwith ("Cannot extract matrix block from: " ^ s)

(* parse a process string like "a<b, <matrix text> >.CONT" or gates or parallel *)


(* Updated parse_proc *)
let rec parse_proc (s : string) : proc =
  let s = String.trim s in
  if s = "0" then Nil
  else if String.length s >= 2 && String.sub s 0 2 = "If" then
     let (cond_str, then_str, else_str) = split_if s in
     let cond = parse_bexp cond_str in
     let p_then = parse_proc then_str in
     let p_else = parse_proc else_str in
     If (cond, p_then, p_else)
  else if String.contains s '|' then
  let parts =
    String.split_on_char '|' s
    |> List.map String.trim
    |> List.filter (fun x -> x <> "")
  in
  parse_parallel parts
  
  else
    (* gate forms *)
    try
      (* X[...]/Y[...]/Z/H *)
      if String.length s >= 2 && String.sub s 0 2 = "X[" then
        let (inside, rest) = extract_bracket_content s in
        let cont =
          if String.trim rest = "" then Nil
          else if rest.[0] = '.' then
            parse_proc (String.sub rest 1 (String.length rest - 1))
          else failwith "expected . after gate"
          in X (inside,cont)
      else if String.length s >= 2 && String.sub s 0 2 = "Y[" then
          let (inside, rest) = extract_bracket_content s in
          let cont =
            if String.trim rest = "" then Nil
            else if rest.[0] = '.' then
              parse_proc (String.sub rest 1 (String.length rest - 1))
            else failwith "expected . after gate"
          in Y (inside, cont)
      else if String.length s >= 2 && String.sub s 0 2 = "Z[" then
          let (inside, rest) = extract_bracket_content s in
          let cont =
            if String.trim rest = "" then Nil
            else if rest.[0] = '.' then
              parse_proc (String.sub rest 1 (String.length rest - 1))
            else failwith "expected . after gate"
          in Z (inside, cont)
      else if String.length s >= 2 && String.sub s 0 2 = "H[" then
          let (inside, rest) = extract_bracket_content s in
          let cont =
            if String.trim rest = "" then Nil
            else if rest.[0] = '.' then
              parse_proc (String.sub rest 1 (String.length rest - 1))
            else failwith "expected . after gate"
          in H (inside, cont)

      (* CNOT[...] *)
      else if String.length s >= 5 && String.sub s 0 5 = "CNOT[" then
        let (inside, rest) = extract_bracket_content s in
        let targets = parse_gate_targets inside in
        let targets_str =
          match targets with
          | [q1; q2] -> q1  ^ q2
          | _ ->
              failwith
                ("CNOT expects exactly two qubits, got: "
                 ^ String.concat "," targets)
        in
        let cont =
          let rest = String.trim rest in
          if rest = "" then Nil
          else if rest.[0] = '.' then
            parse_proc (String.sub rest 1 (String.length rest - 1))
          else
            failwith "Expected '.' after CNOT[...]"
        in
        CNOT (targets_str, cont)

      
      (* SWAP[...] *)
      else if String.length s >= 5 && String.sub s 0 5 = "SWAP[" then
        let (inside, rest) = extract_bracket_content s in
        let targets = parse_gate_targets inside in
        let targets_str =
          match targets with
          | [q1; q2] -> q1 ^ q2
          | _ ->
              failwith
                ("SWAP expects exactly two qubits, got: "
                 ^ String.concat "," targets)
        in
        let cont =
          let rest = String.trim rest in
          if rest = "" then Nil
          else if rest.[0] = '.' then
            parse_proc (String.sub rest 1 (String.length rest - 1))
          else
            failwith "Expected '.' after SWAP[...]"
        in
        SWAP (targets_str, cont)
      
      (* In: a(x).P *)
      else if String.contains s '(' then
        try
          let lpar = String.index s '(' in
          let rpar = String.index_from s lpar ')' in
          let chan = String.sub s 0 lpar |> String.trim in
          let var =
            String.sub s (lpar + 1) (rpar - lpar - 1)
            |> String.trim
          in
          let rest =
            String.sub s (rpar + 1) (String.length s - rpar - 1)
            |> String.trim
          in
          let cont =
            if rest = "" then Nil
            else if rest.[0] = '.' then
               parse_proc (String.sub rest 1 (String.length rest - 1))
            else
               failwith "Expected . after input"
          in
            In (chan, var, cont)
          with Not_found ->
            raise Not_found


      else
        (* fallback to Out parsing *)
        raise Not_found
    with
    | Not_found ->
        (* assume form: chan<payload, matrix> . continuation *)
        try
          let lt = String.index s '<' in
          let chan = String.sub s 0 lt |> String.trim in
          let comma = String.index_from s lt ',' in
          let payload = String.sub s (lt+1) (comma - lt - 1) |> String.trim in
          let (mat_text, after_gt) = extract_matrix_block s in
          let after_gt = String.trim after_gt in
          let cont =
            if String.length after_gt = 0 then Nil
            else if after_gt.[0] = '.' then
              let cont_str = String.sub after_gt 1 (String.length after_gt - 1) |> String.trim in
              parse_proc cont_str
            else failwith ("Expected '.' after matrix block, got: " ^ after_gt)
          in
          let mat = parse_matrix mat_text in
          Out(chan, payload, mat, cont)
        with e -> failwith ("parse_proc error on '" ^ s ^ "': " ^ Printexc.to_string e)
  and parse_parallel parts =
  match parts with
  | [] -> Nil
  | p :: ps ->
      List.fold_left
        (fun acc q -> Par (acc, parse_proc q))
        (parse_proc p)
        ps
        
        
(* Entry point for testing *)
let m = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=0.5; im=0.}; Complex.{re=0.5; im=(0.)} |];
  [| Complex.{re=0.5; im=0.}; Complex.{re=0.5; im=0.} |]
|];;

let mat_st_one = Owl.Dense.Matrix.Z.of_arrays [|
  [| Complex.{re=0.; im=0.}; Complex.{re=0.; im=(0.)} |];
  [| Complex.{re=0.; im=0.}; Complex.{re=1.; im=0.} |]
|];;

classical_store := [ ("flag", false) ]

(*Example 1: A simple measurement *)
let example1 =
  Par(
    Out("a1","b",m, Nil),
    In("a1","x", Nil)
  )

(* Example 2: Apply X to |1>, then measure *)
let example2 =
  Par(
    Par(Out("a1","b",mat_st_one, Nil), X("a1",Nil)),  
    In("a1","x", Nil)
  )

(* Example 3: X gate *)
let example3 =
  Par(
    Out("a","b",m, Nil),
    X("a", Nil)
  )

(*Example 4: H gate*)
let example4 =
  Par(
    Out("a","b",m, Nil),
    H("a", Nil)
  )

(*Example 5: If*)
let example5 =
  Par (
    If (BVar "flag",
        Out_classic ("x","1",Nil),
        Out_classic ("x","0",Nil)),
    Out_classic ("y","1",Nil)
  )


let demo_input = "a<b, 1+2i 3-4i\n5+6i 7+8i\n>.0 | X[a]"
(*let () =
  Printf.printf "Example1 start: %s\n%!" (string_of_proc example1);
  run_all_branches example1;
  Printf.printf "\nExample2 start: %s\n%!" (string_of_proc example2);
  run_all_branches example2;
  Printf.printf "\nExample3 start: %s\n%!" (string_of_proc example3);
  run_all_branches example3;
  Printf.printf "\nExample4 start: %s\n%!" (string_of_proc example4);
  run_all_branches example4;
  Printf.printf "\nExample5 start: %s\n%!" (string_of_proc example5);
  run_all_branches example5;
  
  Printf.printf "Now testing the parser: \n";
  Printf.printf "Input: %s\n\n" demo_input;
  let p = parse_proc demo_input in
  Printf.printf "Parsed: %s\n\n" (string_of_proc p);
  Printf.printf "Reduction tree:\n\n";
  run_all_branches p;
*)
