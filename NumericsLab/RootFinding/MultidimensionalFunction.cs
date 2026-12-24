//--------------------------------------------------------------------------
// <copyright file="MultidimensionalFunction.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using NumericsLab.LinearAlgebra;

namespace NumericsLab.RootFinding;

/// <summary>
/// Represents a function that evaluates a multidimensional argument and writes the resulting values.
/// </summary>
/// <param name="argument">The multidimensional argument.</param>
/// <param name="resultValues">The vector that receives the result values.</param>
public delegate void MultidimensionalFunction(ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues);