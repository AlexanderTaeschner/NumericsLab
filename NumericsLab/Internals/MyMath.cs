// <copyright file="MyMath.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>

using System.Numerics.Tensors;
using System.Runtime.CompilerServices;

namespace NumericsLab.Internals;

internal static class MyMath
{
    /// <summary>
    /// The difference between 1 and the smallest value greater than 1 that
    /// is representable for the data type double.
    /// Value taken from float.h.
    /// </summary>
    public const double Epsilon = 2.2204460492503131e-016;

    /// <summary>
    /// The square root of the difference between 1 and the smallest value greater than 1 that
    /// is representable for the data type double.
    /// </summary>
    public const double EpsilonSqrt = 1.4901161193847656e-008;

    /// <summary>
    /// Represents the smallest positive normalized <see cref="double"/> value.
    /// Value taken from float.h.
    /// </summary>
    public const double SmallestMagnitude = 2.2250738585072014e-308;

    /// <summary>
    /// Returns the absolute value of the first argument
    /// times the sign of the second argument.
    /// </summary>
    /// <param name="value">The first argument.</param>
    /// <param name="signArgument">The second argument.</param>
    /// <returns>The absolute value of the first argument
    /// times the sign of the second argument.</returns>
    public static double Sign(double value, double signArgument) =>
        signArgument >= 0.0
            ? (value >= 0.0 ? value : -value)
            : (value >= 0.0 ? -value : value);

    /// <summary>
    /// Return the largest of the specified values.
    /// </summary>
    /// <param name="values">The values.</param>
    /// <returns>The largest of the specified values.</returns>
    public static double Max(params ReadOnlySpan<double> values)
        => TensorPrimitives.Max(values);

    /// <summary>
    /// Determines whether the specified value is finite.
    /// </summary>
    /// <param name="value">The value to be tested.</param>
    /// <returns>
    /// <see langword="true"/> if the specified value is finite; otherwise, <see langword="false"/>.
    /// </returns>
    [MethodImpl(MethodImplOptions.NoOptimization)]
    public static bool IsFinite(double value) => (value - value).Equals(0.0);

    /// <summary>
    /// Calculate 2 raised to the power of exponent.
    /// </summary>
    /// <param name="exponent">The exponent of the exponentiation.</param>
    /// <returns>2 raised to the power of exponent.</returns>
    public static int Pow2(int exponent)
    {
        int result = 1;

        // If exponent = 0 => result = 1,
        // otherwise shift the 1 exponent times to the left, each time
        // resulting in a multiplication with two.
        for (int j = 1; j <= exponent; j++)
        {
            result <<= 1;
        }

        return result;
    }
}