library(deSolve)



bier_minimal <- function(t, state, params) {
  with(as.list(c(state,params)),{
    consumption <- k1 * G * ATP
    dG <- Vin - consumption
    dATP <- 2 * consumption - (kp * ATP) / (Km + ATP)
    list(c(dG, dATP))
  })
}

params <- c(Vin = 0.92, k1 = 0.02, kp = 6.0, Km = 13.0)
state <- c(G= 3.0, ATP = 4.0)
times <- seq(0, 2000, by = 0.01)

out <- ode(y = state, times = times, func = bier_minimal, parms = params, method = "lsoda")

plot(out)
