:set d true
:set b false
:set rnd false
(if not d and not b and not rnd then
  x0<a, 1 0
  0 0
  >|x0(x0)
else if not d and not b and rnd then
  x0<a, 1 0
  0 0
  >|H[x0].x0(x0)
else if not d and b and not rnd then
  x0<a, 1 0
  0 0
  >|H[x0].x0(x0)
else if not d and b and rnd then
  x0<a, 1 0
  0 0
  >|x0(x0)
else if d and not b and not rnd then
  x0<a, 1 0
  0 0
  >|X[x0].x0(x0)
else if d and not b and rnd then
  x0<a, 1 0
  0 0
  >|X[x0].H[x0].x0(x0)
else if d and b and not rnd then
  x0<a, 1 0
  0 0
  >|X[x0].H[x0].x0(x0)
else
  x0<a, 1 0
  0 0
  >|X[x0].x0(x0)
)
