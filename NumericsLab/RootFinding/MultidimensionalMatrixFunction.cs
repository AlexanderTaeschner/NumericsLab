//--------------------------------------------------------------------------
// <copyright file="MultidimensionalMatrixFunction.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using NumericsLab.LinearAlgebra;

namespace NumericsLab.RootFinding;

/// <summary>
/// Represents a function that evaluates a multidimensional matrix for a specified argument and number of dimensions.
/// </summary>
/// <param name="argument">The vector at which to evaluate the matrix function.</param>
/// <param name="dimensions">The number of dimensions.</param>
/// <returns>The matrix produced for the specified argument and dimensions.</returns>
public delegate ReadOnlyNumericMatrix<double> MultidimensionalMatrixFunction(ReadOnlyNumericVector<double> argument, int dimensions);