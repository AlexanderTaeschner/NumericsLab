//--------------------------------------------------------------------------------------
// <copyright file="AdaptiveSimpsonIntegration.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------------------

namespace NumericsLab.Integration;

/// <summary>
/// Class used to integrate a function via the adaptive simpson method,
/// with the intentation to gnerate a list of relevant function values.
/// </summary>
public static class AdaptiveSimpsonIntegration
{
    /// <summary>
    /// Function used to integrate the specified function in the interval [a,b].
    /// This function should not be used for "real" integration purpose, but
    /// can be used to generate a list of function values sampled by importance
    /// (The routine was adapted from the paper
    /// McKeeman, W. M. 1962. Algorithm 145: Adaptive numerical integration
    /// by Simpson's rule. Commun. ACM 5, 12 (Dec. 1962), 604
    /// DOI= http://doi.acm.org/10.1145/355580.369102)..
    /// </summary>
    /// <param name="function">Function to be evaluated.</param>
    /// <param name="lowerLimit">Lower limit.</param>
    /// <param name="upperLimit">Upper limit.</param>
    /// <param name="epsilon">The tolerance.</param>
    /// <param name="list">List of calculated (x,f(x)) value pairs.</param>
    /// <returns>The calculated integeral.</returns>
    public static double Integrate(
        Func<double, double> function,
        double lowerLimit,
        double upperLimit,
        double epsilon,
        ListOfPoints list)
    {
        // Integral will numerically approximate the
        // integral of the function F between the limits a and b by the
        // application of a modified Simpson's rule. Although eps is a
        // measure of the relative error of the result, the actual error
        // may be very much larger (e.g. whenever the answer is small
        // because a positive area cancelled a negative area). The procedure
        // attempts to minimize the number of function evaluations
        // by using small subdivisions of the interval only where
        // required for the given tolerance;
        FunctionEvaluator fe = new(function, list);

        double integral = Simpson(
            fe,
            lowerLimit,
            upperLimit - lowerLimit,
            fe.Evaluate(lowerLimit),
            4.0 * fe.Evaluate((lowerLimit + upperLimit) / 2.0),
            fe.Evaluate(upperLimit),
            1.0,
            1.0,
            epsilon);
        list.Sort(PointValueComparer);
        return integral;
    }

    /// <summary>
    /// Compares two values using their arguments.
    /// </summary>
    /// <param name="point1">The first point.</param>
    /// <param name="point2">The second point.</param>
    /// <returns>The result of the comparison.</returns>
    public static int PointValueComparer(Point point1, Point point2)
        => point1.Argument.CompareTo(point2.Argument);

    /// <summary>
    /// Simpson integration.
    /// </summary>
    /// <param name="fe">The function to be integrated.</param>
    /// <param name="a">The lower integration limit.</param>
    /// <param name="da">The length of the integration interval.</param>
    /// <param name="fa">The function value at the lower limit.</param>
    /// <param name="fm">The function value at the middle.</param>
    /// <param name="fb">The function value at the upper limit.</param>
    /// <param name="absarea">The absarea.</param>
    /// <param name="est">The estimale.</param>
    /// <param name="eps">The tolerance.</param>
    /// <returns>The result of the integration.</returns>
    private static double Simpson(FunctionEvaluator fe, double a, double da, double fa, double fm, double fb, double absarea, double est, double eps)
    {
        // real procedure Simpson (F, a, da, Fa, Fm, Fb, absarea,est,eps) ;
        // real procedure F; real a, da, Fa, Fm, Fb, absarea, est, eps;
        // begin comment Recursive Simpson's rule;
        // real dx, xl, x2, estl, est2, est3, F1, F2, F3, F4, sum;
        double dx = da / 3.0;
        double x1 = a + dx;
        double x2 = x1 + dx;
        double f1 = 4.0 * fe.Evaluate(a + (dx / 2.0));
        double f2 = fe.Evaluate(x1);
        double f3 = fe.Evaluate(x2);
        double f4 = 4.0 * fe.Evaluate(a + (2.5 * dx));
        double est1 = (fa + f1 + f2) * dx / 6.0;
        double est2 = (f2 + fm + f3) * dx / 6.0;
        double est3 = (f3 + f4 + fb) * dx / 6.0;
        absarea = absarea - Math.Abs(est) + Math.Abs(est1) + Math.Abs(est2) + Math.Abs(est3);
        double sum = est1 + est2 + est3;
        double simpson = ((Math.Abs(est - sum) <= eps * absarea) && (!est.Equals(1.0))) || (a.Equals(a + dx) && x1.Equals(x1 + dx) && x2.Equals(x2 + dx))
            ? sum
            : Simpson(fe, a, dx, fa, f1, f2, absarea, est1, eps / 3.0) + Simpson(fe, x1, dx, f2, fm, f3, absarea, est2, eps / 3.0) + Simpson(fe, x2, dx, f3, f4, fb, absarea, est3, eps / 3.0);
        return simpson;
    }
}