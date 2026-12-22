"""Bandt-Pompe ordinal permutation entropy, separated from amplitude entropy."""
from dataclasses import dataclass
from math import factorial
import numpy as np

@dataclass(frozen=True)
class OrdinalEntropy:
    bits: float
    normalized: float
    patterns: int
    tie_fraction: float
    observed_orders: int

def permutation_entropy(signal,embedding=4,delay=5):
    """Normalized Shannon entropy of ordinal-pattern frequencies.

    Equal-valued patterns are omitted rather than artificially rank-breaking.
    The observed tie fraction is reported; insufficient distinct patterns raise.
    """
    x=np.asarray(signal,dtype=float)
    if x.ndim!=1 or not np.isfinite(x).all() or not isinstance(embedding,(int,np.integer)) or not isinstance(delay,(int,np.integer)) or not 2<=embedding<=7 or delay<1:
        raise ValueError("Invalid signal, embedding or positive integer delay")
    n=len(x)-(embedding-1)*delay
    if n<=0:raise ValueError("Too short for embedding")
    vectors=x[np.arange(n)[:,None]+np.arange(embedding)[None,:]*delay]
    order=np.argsort(vectors,axis=1,kind="stable")
    ordered=np.take_along_axis(vectors,order,axis=1)
    keep=(np.diff(ordered,axis=1)!=0).all(axis=1)
    count=int(keep.sum());tie=float(1-count/n)
    # Conservative sample-size guard (heuristic, not a precision guarantee).
    if count<5*factorial(embedding):raise ValueError("Too few untied ordinal patterns for requested dimension")
    _,counts=np.unique(order[keep],axis=0,return_counts=True)
    p=counts/count
    bits=float(-np.sum(p*np.log2(p)))
    return OrdinalEntropy(bits,float(bits/np.log2(factorial(embedding))),count,tie,len(counts))
