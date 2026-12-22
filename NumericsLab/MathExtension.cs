using System;
using System.Collections.Generic;
using System.Text;

namespace NumericsLab;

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