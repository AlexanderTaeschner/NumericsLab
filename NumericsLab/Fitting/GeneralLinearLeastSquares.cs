//--------------------------------------------------------------------------
// <copyright file="GeneralLinearLeastSquares.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using NumericsLab.Internals;
using NumericsLab.LinearAlgebra;

namespace NumericsLab.Fitting;

/// <summary>
/// Class used to solve general linear least square problem.
/// Algorithm taken from "Numerical Recipes in C++", 3rd edition, Cambridge University Press, 1988-2007.
/// </summary>
public class GeneralLinearLeastSquares
{
    /// <summary>
    /// Stores the calculated uncertainties of the parameters.
    /// </summary>
    private readonly ReadOnlyNumericVector<double> _parameterErrors;

    /// <summary>
    /// Stores the calculated parameters.
    /// </summary>
    private readonly ReadOnlyNumericVector<double> _parameters;

    /// <summary>
    /// Initializes a new instance of the <see cref="GeneralLinearLeastSquares"/> class.
    /// This constructor solves the general linear least square problem which fits a set of data points (x_i, y_i)
    /// with standard deviations sigma_i to a linear combination of any M specified functions (basis functions) X_j(x):
    ///    y(x) = a_0 * X_0(x) + a_1 * X_1(x) + ... + a_(M-1) * X_(M-1)(x).
    /// </summary>
    /// <param name="basisFunctions">The basis functions.</param>
    /// <param name="dataX">The data x_i.</param>
    /// <param name="dataY">The data y_i.</param>
    /// <param name="standardDeviationOfDataY">The standard deviation sigma_i of the i-th data point y_i.</param>
    public GeneralLinearLeastSquares(
        Func<double, double[]> basisFunctions,
        double[] dataX,
        double[] dataY,
        double[] standardDeviationOfDataY)
    {
        int numberOfObservations = dataX.Length;
        double[]? basisFunctionsResult = basisFunctions(dataX[0]) ?? throw new ArithmeticException("BasisFunctions returned null object!");

        int numberOfParameters = basisFunctionsResult.Length;
        if (numberOfParameters > numberOfObservations)
        {
            throw new ArithmeticException(
                "Number of observations less than number of parameters!");
        }

        if (numberOfParameters <= 0)
        {
            throw new ArithmeticException(
                "Number of parameters less than one!");
        }

        // Construct the design matrix A and the vector b.
        // Design matrix: A_ij = X_j(x_i) / sigma_i
        // Vector b: b_i = y_i / sigma_i
        NumericMatrix<double> matrixA = new(numberOfObservations, numberOfParameters);
        NumericVector<double> b = new(numberOfObservations);

        // cannot use for loop because basisFunctionsResult is calculated in the loop
        int i = 0;
        while (i < numberOfObservations)
        {
            double h = standardDeviationOfDataY[i];

            for (int j = 0; j < numberOfParameters; j++)
            {
                matrixA[i, j] = basisFunctionsResult[j] / h;
            }

            b[i] = dataY[i] / h;

            i++;
            if (i < numberOfObservations)
            {
                basisFunctionsResult = basisFunctions(dataX[i]);
            }
        }

        // singular value decomposition
        SingularValueDecomposition singularValueDecomposition =
            new(matrixA);

        ReadOnlyNumericVector<double> a = new(numberOfParameters);
        NumericVector<double> aerr = new(numberOfParameters);
        NumericMatrix<double> cov = new(numberOfParameters, numberOfParameters);
        for (i = 0; i < numberOfParameters; i++)
        {
            double singularValue = singularValueDecomposition.SingularValues[i];
            ReadOnlyNumericVector<double> columnU = singularValueDecomposition.GetMatrixUColumn(i);
            double scaleFactor = columnU.DotProduct(b) / singularValue;
            ReadOnlyNumericVector<double> columnV = singularValueDecomposition.GetMatrixVColumn(i);
            ReadOnlyNumericVector<double> scaledColumVectorOfV = scaleFactor * columnV;
            a += scaledColumVectorOfV;
            for (int j = 0; j < numberOfParameters; j++)
            {
                double oneBySingularValueSquare = Math.Sqr(1.0 / singularValue);
                aerr[j] += Math.Sqr(columnV[j]) * oneBySingularValueSquare;
                for (int k = 0; k < numberOfParameters; k++)
                {
                    cov[j, k] += columnV[j] * columnV[k] * oneBySingularValueSquare;
                }
            }
        }

        _parameters = a;
        _parameterErrors = aerr;
        for (i = 0; i < numberOfParameters; i++)
        {
            _parameterErrors[i] = Math.Sqrt(_parameterErrors[i]);
        }

        CovarianceMatrix = cov;

        ChiSquare = NumericVectorBase<double>.Norm(matrixA.MultiplyWith(a) - b);
        DegreesOfFreedom = numberOfObservations - numberOfParameters;
        ResidualStandardDeviation =
            DegreesOfFreedom != 0
            ? Math.Sqrt(ChiSquare / DegreesOfFreedom)
            : Math.Sqrt(ChiSquare);
    }

    /// <summary>
    /// Prevents a default instance of the <see cref="GeneralLinearLeastSquares"/> class from being created.
    /// </summary>
    private GeneralLinearLeastSquares() => throw new NotSupportedException();

    /// <summary>
    /// Gets the chi square.
    /// </summary>
    /// <value>The chi square.</value>
    public double ChiSquare { get; }

    /// <summary>
    /// Gets the number of degrees of freedom.
    /// </summary>
    /// <value>The degrees of freedom.</value>
    public int DegreesOfFreedom { get; }

    /// <summary>
    /// Gets the residual standard deviation.
    /// </summary>
    public double ResidualStandardDeviation { get; }

    /// <summary>
    /// Gets the covariance matrix.
    /// </summary>
    /// <returns>The covariance matrix.</returns>
    public IReadOnlyMatrix<double> CovarianceMatrix { get; }

    /// <summary>
    /// Gets the parameters.
    /// </summary>
    /// <returns>The parameters.</returns>
    public IReadOnlyVector<double> Parameters { get; }

    /// <summary>
    /// Gets the parameter errors.
    /// </summary>
    /// <returns>The parameter uncertainties.</returns>
    public IReadOnlyVector<double> ParameterErrors => _parameterErrors;

    /// <summary>
    /// Gets the scaled parameter errors.
    /// </summary>
    /// <returns>The parameter uncertainties scaled with the residual standard deviation.</returns>
    public IReadOnlyVector<double> GetScaledParameterErrors()
        => _parameterErrors * ResidualStandardDeviation;
}