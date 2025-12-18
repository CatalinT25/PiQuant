# PiQuant

This is the repository for the PiQuant language. 
Installation instructions:

This project was build in Ubuntu. As such these installation instructions assume the user will use Ubuntu to run the PiQuant interpreter.
To install PiQuant, run the following, in order:

sudo apt install opam ocaml-dune

opam init
opam switch create 5.4.0

eval $(opam env)

Now, in the folder where you downloaded the project files, in a terminal, run:

dune build 

dune exec repl.exe
