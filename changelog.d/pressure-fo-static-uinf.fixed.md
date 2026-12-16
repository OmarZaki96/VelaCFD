- The `pressure` function object no longer refuses a `U` entry naming a
  field that does not exist (such as `U UInf`) in the static modes, which
  never read the velocity (v1912 accepts it).
