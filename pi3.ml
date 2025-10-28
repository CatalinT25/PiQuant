(* pi.ml - a small pi-calculus interpreter in OCaml *)

(* ---------- Utilities & types ---------- *)

(* open Owl *)

module S = Set.Make(String)
open Str
module C = Owl.Dense.Matrix.Z
type name = string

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
  | _ -> 0

(*Function for the first component of a list*)
let first_comp lst =
  match lst with
  | x2 :: _ -> x2
  | _ -> 0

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

(*Apply Hadamard on a qubit (j) in an n-qubit state*)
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

(* Main function: apply a 2-qubit gate 'gate' on logical qubits (i, j) with j > i,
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
      "H[" ^ a ^ "]"
  | Y(a) ->
      "H[" ^ a ^ "]"
  | Z(a) ->
      "H[" ^ a ^ "]"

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
          (*| (Out(a, b, rho, pout), In(a2, x, pin)) when a = a2 ->
              let after_p = subst x b pin in
              let rest = build_rest i j in
              let new_list = pout :: after_p :: rest in
              Some (rebuild_par new_list)  --previous Out-In evaluation*)
          | (In(a2, x, pin), Out(a, b, rho, pout)) when a = a2 ->
              let after_p = subst x b pin in
              let rest = build_rest i j in
              let new_list = pout :: after_p :: rest in
              Some (rebuild_par new_list)
          | (Out(a, b, rho, pout),H(x)) when a = x ->
              let qubit_index = positions_in_s1 a x in
              let int_index = first_comp qubit_index in 
              let qubit_list = split_alpha_num a in
              let n_qubits = List.length qubit_list in 
              let after_h = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot (hadamard_on_qubit n_qubits int_index) rho) (hermitian (hadamard_on_qubit n_qubits int_index)), pout) in
              let rest = build_rest i j in
              let new_list = pout :: after_h :: rest in
              Some (rebuild_par new_list)
          | (Out(a, b, rho, pout),X(x)) when a = x ->
              let qubit_index = positions_in_s1 a x in
              let int_index = first_comp qubit_index in 
              let qubit_list = split_alpha_num a in
              let n_qubits = List.length qubit_list in 
              let after_h = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot (x_on_qubit n_qubits int_index) rho) (hermitian (x_on_qubit n_qubits int_index)), pout) in
              let rest = build_rest i j in
              let new_list = pout :: after_h :: rest in
              Some (rebuild_par new_list)
          | (Out(a, b, rho, pout),Y(x)) when a = x ->
              let qubit_index = positions_in_s1 a x in
              let int_index = first_comp qubit_index in 
              let qubit_list = split_alpha_num a in
              let n_qubits = List.length qubit_list in 
              let after_h = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot (y_on_qubit n_qubits int_index) rho) (hermitian (y_on_qubit n_qubits int_index)), pout) in
              let rest = build_rest i j in
              let new_list = pout :: after_h :: rest in
              Some (rebuild_par new_list)
          | (Out(a, b, rho, pout),Z(x)) when a = x ->
              let qubit_index = positions_in_s1 a x in
              let int_index = first_comp qubit_index in 
              let qubit_list = split_alpha_num a in
              let n_qubits = List.length qubit_list in 
              let after_h = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot (z_on_qubit n_qubits int_index) rho) (hermitian (z_on_qubit n_qubits int_index)), pout) in
              let rest = build_rest i j in
              let new_list = pout :: after_h :: rest in
              Some (rebuild_par new_list)
          | (Out(a, b, rho, pout),SWAP(x)) when a = x ->
              let after_h = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot swap_mat rho) (hermitian swap_mat), pout) in
              let rest = build_rest i j in
              let new_list = pout :: after_h :: rest in
              Some (rebuild_par new_list)
          | (Out(a, b, rho, pout),CNOT(x)) when a = x ->
              let qubit_index = positions_in_s1 a x in
              let int_index1 = first_comp qubit_index in
              let int_index2 = second_comp qubit_index in 
              let qubit_list = split_alpha_num a in
              let n_qubits = List.length qubit_list in 
              let after_h = Out(a, b, Owl.Dense.Matrix.Z.dot (Owl.Dense.Matrix.Z.dot (cnot_at_qubits rho int_index1 int_index2) rho) (hermitian (cnot_at_qubits rho int_index1 int_index2)), pout) in
              let rest = build_rest i j in
              let new_list = pout :: after_h :: rest in
              Some (rebuild_par new_list)
          | _ -> loop_j (j+1)
      in
      loop_j 0
  in
  loop_i 0

(* --- try_comm_split_in_list: Out-In split producing weighted successors --- *)
(* Returns Some [(p0, prob0); (p1, prob1)] when a matching Out(a,b,M, pout) & In(a,x,Pin)
   is found. The replacement process for each branch is Rep(Out(a,"0",M, pout)) or Rep(Out(a,"1",M,pout))
   inserted in place of the original pair. The two probabilities are computed
   from the matrix M  *)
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
              let rep0 = Rep (Out (a, "0", m_out, pout)) in
              let rep1 = Rep (Out (a, "1", m_out, pout)) in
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
  | In(_,_,_) -> []
  (*| MatProc(_,_,_) -> []     by itself doesn't reduce unless paired *)
  | H(_) -> []
  | X(_) -> []
  | Y(_) -> []
  | Z(_) -> []
  | CNOT(_) -> []
  | SWAP(_) -> []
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



(*)let run_steps ?(max_steps=10) p =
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
            Printf.printf "%sBranch %d (prob = %.4f):\n%!"
              (String.make (2 * (depth + 1)) ' ') i prob;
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

let example1 =
  Par(
    Out("a","b",m, Nil),
    In("a","x", Out("x","c",m, Nil))
  )

(* Example 2: replication *)
let example2 =
  Par(
    Rep(Out("a","b",m, Nil)),   (* !a<b>.0 *)
    In("a","x", Out("x","c",m, Nil))
  )

(* Example 3: new (scope) *)
let example3 =
  New("n",
      Par(
        Out("a","n",m, Nil),
        In("a","x", Out("x","c",m, Nil))
      )
     )

let example4 =
  Par(
    Out("a","b",m, Nil),
    H("a")
  )

(* Entry point for testing *)
let () =
  Printf.printf "Example1 start: %s\n%!" (string_of_proc example1);
  run_all_branches ~max_depth:5 example1;
  Printf.printf "\nExample2 start: %s\n%!" (string_of_proc example2);
  run_all_branches ~max_depth:6 example2;
  Printf.printf "\nExample3 start: %s\n%!" (string_of_proc example3);
  run_all_branches ~max_depth:6 example3;
  Printf.printf "\nExample4 start: %s\n%!" (string_of_proc example4);
  run_all_branches ~max_depth:6 example4;

