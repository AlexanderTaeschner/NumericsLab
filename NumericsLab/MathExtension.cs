// <copyright file="MathExtension.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>

namespace NumericsLab;

/// <summary>
/// Provides extension methods for mathematical operations.
/// </summary>
public static class MathExtension
{
    extension(System.Math)
    {
        /// <summary>
        /// Returns the square of a specified number.
        /// </summary>
        /// <param name="x">The number to square.</param>
        /// <returns>The square of <paramref name="x" />.</returns>
        public static double Sqr(double x) => x * x;
    }
}