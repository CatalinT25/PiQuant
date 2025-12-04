(* pi.ml - a small pi-calculus interpreter in OCaml *)

(* ---------- Utilities & types ---------- *)

(* open Owl *)

module S = Set.Make(String)
open Str
module C = Owl.Dense.Matrix.Z
type name = string
type expr = bool

(* Process syntax (AST) *)
type proc =
  | Nil                        (* 0 *)
  | Out of name * name * Owl.Dense.Matrix.Z.mat * proc  (* a<b,rho>.P *)
  | Out_classic of name * name * proc (*the classical a<b>.P*)
  | In  of name * string * proc (* a(x).P -- binder is the string *)
  | Par of proc * proc         (* P | Q *)
  | New of string * proc       (* (ν x) P *)
  | Rep of proc                (* !P *)
  | H of string                (* Hadamard gate*)
  | X of string                (* X gate*)
  | Y of string                (* Y gate*)
  | Z of string                (* Z gate*)
  | CNOT of string             (* CNOT gate*)
  | SWAP of string             (* SWAP gate*)
  | If of expr * proc * proc                (* if expr then p else q *)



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

let string_of_expr e =
   if e then "true" else "false" 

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
      "(ν " ^ x ^ ") " ^ string_of_proc p'
  | Rep p' ->
      "!" ^ string_of_proc p'
  | H(a) ->
      "H[" ^ a ^ "]"
  | X(a) ->
      "X[" ^ a ^ "]"
  | Y(a) ->
      "Y[" ^ a ^ "]"
  | Z(a) ->
      "Z[" ^ a ^ "]"
  | CNOT(a) -> 
      "CNOT[" ^ a ^ "]"
  | SWAP(a) ->
      "SWAP[" ^ a ^ "]"
  | Out_classic(a,b,p') ->
       a ^ "<" ^ b ^ ">." ^ string_of_proc p'
  | If(e, p1, p2) ->
       "If "^ string_of_expr e ^ " then " ^ string_of_proc p1 ^ " else " ^ string_of_proc p2
  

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

(* ---------- One-step reduction ---------- *)

(* Try to perform one communication between an Out and an In in a parallel list.
   Returns Some new_process or None. *)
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

  (* scan pairs (i,j) looking for matching Out/In (either order) *)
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
          | (In(a2, x, pin), Out(a, b, rho, pout)) when a = a2 ->
              let after_p = subst x b pin in
              let rest = build_rest i j in
              let new_list = pout :: after_p :: rest in
              Some (rebuild_par new_list)
          | (Out(a, b, rho, pout),H(x)) ->
              let pos_list = positions_in_s1 a x in
              (match pos_list with
               | idx :: _ ->
                   let int_index = idx in
                   let qubit_list = split_alpha_num a in
                   let n_qubits = List.length qubit_list in
                   let u = hadamard_on_qubit n_qubits int_index in
                   let after_h = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot u rho) (hermitian u), pout)
                   in
                   let rest = build_rest i j in
                   let new_list = pout :: after_h :: rest in
                   Some (rebuild_par new_list)
               | [] -> loop_j (j+1))
              
          | (Out(a, b, rho, pout),X(x)) ->
              let pos_list = positions_in_s1 a x in
              (match pos_list with
               | idx :: _ ->
                   let int_index = idx in
                   let qubit_list = split_alpha_num a in
                   let n_qubits = List.length qubit_list in
                   let u = x_on_qubit n_qubits int_index in
                   let after_x = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot u rho) (hermitian u), pout) in
                   let rest = build_rest i j in
                   Some (rebuild_par (pout :: after_x :: rest))
               | [] -> loop_j (j+1))
              
          | (Out(a, b, rho, pout),Y(x)) ->
              let pos_list = positions_in_s1 a x in
              (match pos_list with
               | idx :: _ ->
                   let int_index = idx in
                   let n_qubits = List.length (split_alpha_num a) in
                   let u = y_on_qubit n_qubits int_index in
                   let after_y = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot u rho) (hermitian u), pout) in
                   let rest = build_rest i j in
                   Some (rebuild_par (pout :: after_y :: rest))
               | [] -> loop_j (j+1))
               
          | (Out(a, b, rho, pout),Z(x)) ->
              let pos_list = positions_in_s1 a x in
              (match pos_list with
               | idx :: _ ->
                   let int_index = idx in
                   let n_qubits = List.length (split_alpha_num a) in
                   let u = z_on_qubit n_qubits int_index in
                   let after_z = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot u rho) (hermitian u), pout) in
                   let rest = build_rest i j in
                   Some (rebuild_par (pout :: after_z :: rest))
               | [] -> loop_j (j+1))
               
          | (Out(a, b, rho, pout),SWAP(x)) ->
              let pos_list = positions_in_s1 a x in
              (match first_two_indices pos_list with
               | Some (i1, i2) ->
                   let n_qubits = List.length (split_alpha_num a) in
                   let u = swap_qubits rho i1 i2 in
                   let after_swap = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot u rho) (hermitian u), pout) in
                   let rest = build_rest i j in
                   Some (rebuild_par (pout :: after_swap :: rest))
               | None -> loop_j (j+1))

          | (Out(a, b, rho, pout),CNOT(x)) ->
              let pos_list = positions_in_s1 a x in
              (match first_two_indices pos_list with
               | Some (c_idx, t_idx) ->
                   let n_qubits = List.length (split_alpha_num a) in
                   let u = cnot_at_qubits rho c_idx t_idx in
                   let after_cnot = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot u rho) (hermitian u), pout) in
                   let rest = build_rest i j in
                   Some (rebuild_par (pout :: after_cnot :: rest))
               | None -> loop_j (j+1))
      in
      loop_j 0
  in
  loop_i 0

(* --- try_comm_split_in_list: Out-In split producing weighted successors --- *)
(* Returns Some [(p0, prob0); (p1, prob1)] when a matching Out(a,b,rho, pout) & In(a,x,Pin)
   is found. The replacement process for each branch is Rep(Out_classic(a,"0", pout)) or Rep(Out_classic(a,"1",pout))
   inserted in place of the original pair. The two probabilities are computed
   from the matrix rho  *)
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
          | (Out(a, _b, m_out, pout), In(a2, _x, _pin)) when a = a2 ->
              let rest = build_rest i j in
              let rep0 = Rep (Out_classic (a, "0", pout)) in
              let rep1 = Rep (Out_classic (a, "1", pout)) in
              let p0 = rebuild_par (compact_par (rep0 :: rest)) in
              let p1 = rebuild_par (compact_par (rep1 :: rest)) in
              let prob0 = (Owl.Dense.Matrix.Z.trace(Owl.Dense.Matrix.Z.dot meas m_out)).re in
              let prob1 = 1.0 -. prob0 in
              Some [ (p0, prob0); (p1, prob1) ]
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
  | Rep p' ->
      (* !P -> P | !P *)
      Some (Par (p', Rep p'))

(* --- step_choices returns a list of (proc * probability) successors --- *)
(* For deterministic/unweighted steps we use probability = 1.0 *)
let rec step_choices (p : proc) : (proc * float) list =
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

let run_all_branches ?(max_depth=5) p =
  let rec explore depth prob_so_far proc =
    Printf.printf "%sProcess (depth %d, cumulative prob = %.5f): %s\n%!"
      (String.make (2 * depth) ' ')
      depth prob_so_far
      (string_of_proc proc);
    if depth >= max_depth then
      Printf.printf "%sReached max depth.\n%!" (String.make (2 * depth) ' ')
    else
      match step_choices proc with
      | [] ->
          Printf.printf "%sNo further reductions.\n%!" (String.make (2 * depth) ' ')
      | choices ->
          List.iteri (fun i (p', prob) ->
            Printf.printf "%sBranch %d:\n%!"
              (String.make (2 * (depth + 1)) ' ') i;
            explore (depth + 1) (prob_so_far *. prob) p'
          ) choices
  in
  explore 0 1.0 p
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

(*Example 1: A simple measurement*)
let example1 =
  Par(
    Out("a","b",m, Nil),
    In("a","x", Nil)
  )

(* Example 2: Apply X to |1>, then measure *)
let example2 =
  Par(
    Par(Out("a","b",mat_st_one, Nil), X("a")),  
    In("a","x", Nil)
  )

(* Example 3: X gate *)
let example3 =
  Par(
    Out("a","b",m, Nil),
    X("a")
  )

(*Example 4: H gate*)
let example4 =
  Par(
    Out("a","b",m, Nil),
    H("a")
  )




(*==============================*)
(*===Parser code below==========*)
(*==============================*)

(*
let tokenize (s : string) : string list =
  let separators = ['('; ')'; ','; '.'; '|'] in
  let buf = Buffer.create 16 in
  let tokens = ref [] in
  let flush_buf () =
    if Buffer.length buf > 0 then (
      tokens := Buffer.contents buf :: !tokens;
      Buffer.clear buf
    )
  in
  String.iter (fun c ->
    if List.mem c separators then (
      flush_buf ();
      tokens := (String.make 1 c) :: !tokens
    ) else if c = ' ' || c = '\t' || c = '\n' then
      flush_buf ()
    else
      Buffer.add_char buf c
  ) s;
  flush_buf ();
  List.rev !tokens
*)



(* parse a complex literal like "1+2i" or "3-4i" or "2i" or "5" *)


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
let rec parse_proc (s : string) : proc =
  let s = String.trim s in
  if s = "0" then Nil
  else if String.contains s '|' then
    let parts = String.split_on_char '|' s |> List.map String.trim in
    (match parts with
     | [p1; p2] -> Par(parse_proc p1, parse_proc p2)
     | _ -> failwith "Only binary | supported in parser")
  else if String.length s >= 3 && String.sub s 0 2 = "X[" then
    let inside = String.sub s 2 (String.length s - 3) in X (String.trim inside)
  else if String.length s >= 3 && String.sub s 0 2 = "Y[" then
    let inside = String.sub s 2 (String.length s - 3) in Y (String.trim inside)
  else if String.length s >= 3 && String.sub s 0 2 = "Z[" then
    let inside = String.sub s 2 (String.length s - 3) in Z (String.trim inside)
  else if String.length s >= 3 && String.sub s 0 2 = "H[" then
    let inside = String.sub s 2 (String.length s - 3) in H (String.trim inside)
  else
    (* assume form: chan<payload, matrix> . continuation *)
    try
      let lt = String.index s '<' in
      let chan = String.sub s 0 lt |> String.trim in
      (* payload is upto first comma after lt *)
      let comma = String.index_from s lt ',' in
      let payload = String.sub s (lt+1) (comma - lt - 1) |> String.trim in
      (* extract matrix text and remainder (starting with '>' ) *)
      let (mat_text, after_gt) = extract_matrix_block s in
      (* after_gt begins with ".CONT..." likely *)
      let after_gt = String.trim after_gt in
      (* expect a dot before continuation *)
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


(* Entry point for testing *)
let demo_input = "a<b, 1+2i 3-4i\n5+6i 7+8i\n>.0 | X[a]"
let () =
  Printf.printf "Example1 start: %s\n%!" (string_of_proc example1);
  run_all_branches ~max_depth:6 example1;
  Printf.printf "\nExample2 start: %s\n%!" (string_of_proc example2);
  run_all_branches ~max_depth:6 example2;
  Printf.printf "\nExample3 start: %s\n%!" (string_of_proc example3);
  run_all_branches ~max_depth:6 example3;
  Printf.printf "\nExample4 start: %s\n%!" (string_of_proc example4);
  run_all_branches ~max_depth:6 example4;
  Printf.printf "Now testing the parser: \n";
  Printf.printf "Input: %s\n\n" demo_input;
  let p = parse_proc demo_input in
  Printf.printf "Parsed: %s\n\n" (string_of_proc p);
  Printf.printf "Reduction tree:\n\n";
  run_all_branches ~max_depth:4 p;
