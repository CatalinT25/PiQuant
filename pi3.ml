(* pi.ml - a small pi-calculus interpreter in OCaml *)

(* ---------- Utilities & types ---------- *)

(* open Owl *)

module S = Set.Make(String)

type name = string

(* Process syntax (AST) *)
type proc =
  | Nil                        (* 0 *)
  | Out of name * name * Owl.Dense.Matrix.Z.mat * proc  (* a<b,rho>.P *)
  | In  of name * string * proc (* a(x).P -- binder is the string *)
  | Par of proc * proc         (* P | Q *)
  | New of string * proc       (* (ν x) P *)
  | Rep of proc                (* !P *)
  | H of string                (* Hadamard gate*)
  | X of string                (* X gate*)
  | Y of string                (* Y gate*)
  | Z of string                (* Z gate*)
  | CNOT of string * string    (* CNOT gate*)
  | SWAP of string * string    (* SWAP gate*)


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
          | (Out(a, b, rho, pout), In(a2, x, pin)) when a = a2 ->
              let after_p = subst x b pin in
              let rest = build_rest i j in
              let new_list = pout :: after_p :: rest in
              Some (rebuild_par new_list)
          | (In(a2, x, pin), Out(a, b, rho, pout)) when a = a2 ->
              let after_p = subst x b pin in
              let rest = build_rest i j in
              let new_list = pout :: after_p :: rest in
              Some (rebuild_par new_list)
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

(* ---------- Multi-step reduction (with limit) ---------- *)

(*let rec multi_step ?(limit=100) p =
  if limit <= 0 then p
  else
    match step p with
    | None -> p
    | Some p' -> multi_step ~limit:(limit-1) p'*)

(* ---------- Examples / driver ---------- *)



let run_steps ?(max_steps=10) p =
  let rec aux n q =
    if n > max_steps then ()
    else (
      Printf.printf "Step %d: %s\n%!" (n) (string_of_proc q);
      match step q with
      | None -> Printf.printf "No more reductions.\n%!"
      | Some q' -> aux (n+1) q')
  in aux 0 p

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

(* Entry point for testing *)
let () =
  Printf.printf "Example1 start: %s\n%!" (string_of_proc example1);
  run_steps ~max_steps:5 example1;
  Printf.printf "\nExample2 start: %s\n%!" (string_of_proc example2);
  run_steps ~max_steps:6 example2;
  Printf.printf "\nExample3 start: %s\n%!" (string_of_proc example3);
  run_steps ~max_steps:6 example3
