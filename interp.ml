(* interp.ml -- minimal multi-line interpreter for your piquant.
   Assumes the main simulator is in module Pi3 (pi3.ml).
*)

open Printf
open Pi3    (* <-- change to Pi3 if your simulator module is Pi3 *)

(* Count occurrences of a char in a string *)
let count_char s c =
  let cnt = ref 0 in
  String.iter (fun ch -> if ch = c then incr cnt) s;
  !cnt

(* Parse "true"/"false" *)
let parse_bool s =
  match String.lowercase_ascii s with
  | "true" -> true
  | "false" -> false
  | _ -> failwith ("Not a boolean: " ^ s)

let print_store () =
  if !(Pi3.classical_store) = [] then
    Printf.printf "(store empty)\n%!"
  else
    List.iter
      (fun (k,v) -> Printf.printf "%s = %b\n%!" k v)
      !(Pi3.classical_store)

let handle_command s =
  let parts =
    s |> String.trim |> String.split_on_char ' ' |> List.filter ((<>) "")
  in
  match parts with
  | [":store"] ->
      print_store ();
      true

  | [":clear"] ->
      Pi3.set_store [];
      Printf.printf "Store cleared.\n%!";
      true

  | [":set"; name; value] ->
      let b = parse_bool value in
      Pi3.set_bool name b;
      Printf.printf "Set %s = %b\n%!" name b;
      true
  | [":example1"] ->
      Printf.printf "Example1 - simple measurement: %s\n%!" (string_of_proc Pi3.example1);
      Pi3.run_all_branches Pi3.example1;
      true
  | [":example2"] ->
      Printf.printf "Example2 - X gate, then measurement: %s\n%!" (string_of_proc Pi3.example2);
      Pi3.run_all_branches Pi3.example2;
      true
  | [":example3"] ->
      Printf.printf "Example3 - X gate: %s\n%!" (string_of_proc Pi3.example3);
      Pi3.run_all_branches Pi3.example3;
      true
  | [":example4"] ->
      Printf.printf "Example4 - H gate: %s\n%!" (string_of_proc Pi3.example4);
      Pi3.run_all_branches Pi3.example4;
      true
  | [":pbit1"] ->
      Printf.printf "p-bit example 1 - measurement x(xr), keeps the time: %s\n%!" (string_of_proc Pi3.example6);
      Pi3.run_all_branches Pi3.example6;
      true
  | [":pbit2"] ->
      Printf.printf "p-bit example 2 - measurement x{xr}, drops the time: %s\n%!" (string_of_proc Pi3.example7);
      Pi3.run_all_branches Pi3.example7;
      true
  | [":pbit3"] ->
      Printf.printf "p-bit example 3 - Inp evaluated 3 times, then HALT: %s\n%!" (string_of_proc Pi3.example8);
      Pi3.run_all_branches Pi3.example8;
      true
  | [":seed"; n] ->
      (match int_of_string_opt n with
       | Some k ->
           Random.init k;
           Printf.printf "Random seed set to %d (p-bit updates are now reproducible).\n%!" k
       | None -> Printf.printf "Usage: :seed <integer>\n%!");
      true
  | [":maxsteps"; n] ->
      (match int_of_string_opt n with
       | Some k when k > 0 ->
           Pi3.max_steps := k;
           Printf.printf "Reduction paths now stop after %d steps.\n%!" k
       | _ -> Printf.printf "Usage: :maxsteps <positive integer>\n%!");
      true
  | _ ->
      false
(* Read lines until the number of '<' equals number of '>' (handles multiline matrices).
   Returns the concatenated string (lines joined with '\n').
   If EOF encountered on first prompt, raise End_of_file to quit; if EOF after some input, treat as finishing input. *)
let read_complete_input prompt =
  Printf.printf "%s%!" prompt;
  let first =
    try read_line ()
    with End_of_file -> raise End_of_file
  in
  let buffer = Buffer.create 256 in
  Buffer.add_string buffer first;
  Buffer.add_char buffer '\n';
  (* Number of unclosed '<', and of unclosed '(' or '[', in a line
     (may be negative). *)
  let open_angles line = count_char line '<' - count_char line '>' in
  let open_parens line =
    count_char line '(' - count_char line ')'
    + count_char line '[' - count_char line ']'
  in
  (* Keep reading while a matrix block <...>, a parenthesised group (...)
     or a bracketed list [...] is still open, so matrices, long (nested) If
     expressions and Inp[...] with a large j can span several lines. *)
  let rec loop angles parens =
    if angles <= 0 && parens <= 0 then Buffer.contents buffer
    else
      begin
        Printf.printf "... %!";  (* simple continuation prompt *)
        match read_line () with
        | line ->
            Buffer.add_string buffer line;
            Buffer.add_char buffer '\n';
            loop (angles + open_angles line) (parens + open_parens line)
        | exception End_of_file ->
            (* treat EOF as end of input *)
            Buffer.contents buffer
      end
  in
  loop (open_angles first) (open_parens first)





(* Main loop *)
let () =
  Printf.printf 
       " 
     @@@@@@@@@@@@@@@@@@@@@@@  
  @@@@@@@@@@@@@@@@@@@@@@@@@@  
 @@@      ++         ++       
                   +++        
      +++++       ++++        
      ++++                    Welcome to the PiQuant interpreter!  Paste a process (matrices may span lines).
                +++++         
     +++++               
                +++++         Commands: :store | :set <name> <true|false> | :clear | :example1 up to :example4 | :pbit1 up to :pbit3 | :seed <n> | :maxsteps <n>
      ++++                    
                  ++++        
       ++++                
                   +++        
         ++                
         +++         ++       
          ++         ++       
                                                                         
                        \n";
  (*Printf.printf "Welcome to the PiQuant interpreter!  Paste a process (matrices may span lines).\n";
  Printf.printf "Commands: :store | :set <name> <true|false> | :clear\n%!";*)
  try
    while true do
      try
        let s = read_complete_input "PiQuant> " in
        let s_trim = String.trim s in
        if s_trim = "" then ()
        else if handle_command s_trim then ()
        else
          try
            let p = Pi3.parse_proc s in
            Pi3.run_all_branches p
          with ex ->
            Printf.printf "Parse or runtime error: %s\n%!"
              (Printexc.to_string ex)
      with End_of_file ->
        Printf.printf "\nGoodbye.\n%!";
        exit 0
    done
  with ex ->
    Printf.printf "Unexpected error: %s\n%!" (Printexc.to_string ex);
    exit 1

