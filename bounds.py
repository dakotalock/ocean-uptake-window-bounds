"""Exact moment witnesses and evaluated first-order ocean uptake intervals."""
from fractions import Fraction as F
from math import expm1, isfinite


def witnesses(mean, variance, horizon):
    m,v,M=(F(str(x)) for x in (mean,variance,horizon))
    if M<=0 or not 0<=m<=M or not 0<=v<=m*(M-m):
        raise ValueError("incompatible horizon, mean, or variance")
    if not v:
        return ((m,F(1)),),((m,F(1)),)
    b=m+v/m
    a=m-v/(M-m)
    return ((F(0),1-m/b),(b,m/b)),((a,(M-m)/(M-a)),(M,(m-a)/(M-a)))


def evaluate(law,k):
    k=float(k)
    if not isfinite(k) or k<0:
        raise ValueError("k must be finite and nonnegative")
    return sum(float(w)*(-expm1(-k*float(t))) for t,w in law)


def bounds(mean,variance,horizon,k):
    low,high=witnesses(mean,variance,horizon)
    return evaluate(low,k),evaluate(high,k)


def mean_only(mean,horizon,k):
    m,M=(F(str(x)) for x in (mean,horizon))
    if M<=0 or not 0<=m<=M:
        raise ValueError("incompatible horizon or mean")
    return evaluate(((M,m/M),),k),evaluate(((m,F(1)),),k)


if __name__=="__main__":
    for label,values in [("mean only",mean_only(10,40,.06)),
                         ("mean and variance",bounds(10,49,40,.06))]:
        print(f"{label}: [{values[0]:.4%}, {values[1]:.4%}]")
    print("Endpoint distributions (days, probability):",witnesses(10,49,40))
