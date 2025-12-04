(* repl.ml — interactive REPL that uses Pi3 module from pi.ml *)

open Printf
open Pi3        (* <- IMPORTANT: use names from pi.ml (module Pi3) *)

(* copy the helper functions / REPL loop from earlier, but refer to
   parse_proc, string_of_proc, step_choices, run_all_branches etc. directly. *)

let choose_first_successor p =
  match Pi3.step_choices p with
  | [] -> None
  | (p', _) :: _ -> Some p'

let show_choices p =
  let succs = Pi3.step_choices p in
  if succs = [] then
    printf "No reductions available (process is stuck or irreducible).\n%!"
  else begin
    printf "Available reductions (count = %d):\n%!" (List.length succs);
    List.iteri (fun i (p', prob) ->
      printf "  [%d] (p = %.6f): %s\n%!" i prob (Pi3.string_of_proc p')
    ) succs
  end

let step_once p =
  match choose_first_successor p with
  | None ->
      printf "No step possible (stuck or irreducible).\n%!";
      p, false
  | Some p' ->
      printf "Stepped -> %s\n%!" (Pi3.string_of_proc p');
      (p', true)

let rec run_n_steps n p =
  if n <= 0 then p
  else match choose_first_successor p with
    | None -> p
    | Some p' -> run_n_steps (n-1) p'

let print_help () =
  print_endline "Commands:";
  print_endline "  :help            - show this message";
  print_endline "  :quit / :q       - quit";
  print_endline "  :show            - pretty-print current process";
  print_endline "  :choices         - show all possible one-step successors (with probabilities)";
  print_endline "  :step            - take one deterministic step (first available successor)";
  print_endline "  :nstep N         - take N deterministic steps (choose first successor each time)";
  print_endline "  :run_tree D      - print the reduction tree up to depth D";
  print_endline "  :reset           - enter a new initial process";
  print_endline "  Any other input  - treated as a pi-calculus expression to parse and set as current process.";
  ()

let rec repl_loop () =
  let rec loop current_proc =
    printf "\npi> %!";
    let line =
      try read_line ()
      with End_of_file -> (print_endline ""; ":quit")
    in
    let tok = String.trim line in
    if tok = "" then loop current_proc else
    match tok with
    | ":quit" | ":q" -> print_endline "Bye."; ()
    | ":help" -> print_help (); loop current_proc
    | ":show" -> print_endline ("Current process: " ^ Pi3.string_of_proc current_proc); loop current_proc
    | ":choices" -> show_choices current_proc; loop current_proc
    | ":step" ->
        let (p', progressed) = step_once current_proc in
        if progressed then loop p' else loop current_proc
    | _ when String.length tok >= 6 && String.sub tok 0 6 = ":nstep" ->
        (try
           let arg = String.trim (String.sub tok 6 (String.length tok - 6)) in
           let n = int_of_string arg in
           let final = run_n_steps n current_proc in
           print_endline ("After " ^ string_of_int n ^ " steps: " ^ Pi3.string_of_proc final);
           loop final
         with _ -> print_endline "Usage: :nstep N"; loop current_proc)
    | _ when String.length tok >= 8 && String.sub tok 0 8 = ":run_tree" ->
        (try
           let arg = String.trim (String.sub tok 8 (String.length tok - 8)) in
           let depth = if arg = "" then 4 else int_of_string arg in
           Pi3.run_all_branches ~max_depth:depth current_proc;
           loop current_proc
         with _ -> print_endline "Usage: :run_tree D"; loop current_proc)
    | ":reset" ->
        printf "Enter new process:\npi> %!"; (try
          let new_line = read_line () in
          let p = Pi3.parse_proc new_line in
          printf "Parsed: %s\n%!" (Pi3.string_of_proc p);
          loop p
        with ex -> printf "Parse error: %s\n" (Printexc.to_string ex); loop current_proc)
    | _ ->
        (try
           let p = Pi3.parse_proc tok in
           printf "Parsed process: %s\n%!" (Pi3.string_of_proc p);
           loop p
         with ex ->
           printf "Parse error: %s\n" (Printexc.to_string ex);
           loop current_proc)
  in
  print_endline "π-calculus REPL (type :help for commands).";
  print_endline "Enter an initial process (or type :quit):";
  (try
     printf "pi> %!";
     let first = read_line () in
     if String.trim first = ":quit" then (print_endline "Bye."; ())
     else
       let init_proc =
         try Pi3.parse_proc first
         with ex -> (printf "Parse error: %s\nStarting with Nil.\n%!" (Printexc.to_string ex); Pi3.Nil)
       in
       printf "Starting with: %s\n%!" (Pi3.string_of_proc init_proc);
       loop init_proc
   with End_of_file -> print_endline "Bye.")
;;

let () = repl_loop ()
