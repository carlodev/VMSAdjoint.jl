"""
    regularize_airfoil(ad, iter, regularization)

The design `ad`, smoothed by `regularization.fun` every `regularization.iter_reg`
iterations when the regularization is active (off by default), unchanged
otherwise.
"""
function regularize_airfoil(ad::AirfoilDesign, iter::Int64, regularization::Regularization)
    @unpack active, iter_reg, fun = regularization

    ad_reg = active && mod(iter, iter_reg) == 0 ? regularize_airfoil(ad, fun) : ad

    return ad_reg
end

function regularize_airfoil(ad::AirfoilDesign, fun::Function)
    println("--- Regularization Airfoil ---")
    ap = airfoil_points(ad)
    yu_reg = fun(ap.xu, ap.yu) #regularize top points airfoil
    yl_reg = fun(ap.xl, ap.yl) #regularize bottom points airfoil
    ap_new = AirfoilPoints(ap.xu, yu_reg, ap.xl, yl_reg)
    regularize_airfoil(ad, ap_new)
end

"An RBF design on the smoothed points `ap_new`: a new baseline, with the same control points."
regularize_airfoil(ad::RBFDesign, ap_new::AirfoilPoints) = RBFDesign(ad.rbfg, ap_new)

regularize_airfoil(ad::AirfoilDesign, ::AirfoilPoints) =
    throw(ArgumentError("the regularization supports RBF designs only, got $(nameof(typeof(ad)))"))
