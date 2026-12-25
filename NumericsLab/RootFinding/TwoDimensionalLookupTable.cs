//-----------------------------------------------------------------------
// <copyright file="TwoDimensionalLookupTable.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//-----------------------------------------------------------------------

namespace NumericsLab.RootFinding;

/// <summary>
/// Implementation of the TwoDimensionalLookupTable class.
/// </summary>
/// <typeparam name="TKeys">The type of the keys.</typeparam>
/// <typeparam name="TValue">The type of the values.</typeparam>
public class TwoDimensionalLookupTable<TKeys, TValue>
    where TKeys : notnull
    where TValue : struct
{
    /// <summary>
    /// Stores the two dimensional dictionary.
    /// </summary>
    private readonly Dictionary<TKeys, Dictionary<TKeys, TValue>> _internalDictionary = [];

    /// <summary>
    /// Adds the specified keys and value to the dictionary.
    /// </summary>
    /// <param name="key1">The first key.</param>
    /// <param name="key2">The second key.</param>
    /// <param name="value">The value.</param>
    public void Add(TKeys key1, TKeys key2, TValue value)
    {
        if (!_internalDictionary.TryGetValue(key1, out Dictionary<TKeys, TValue>? key2Dictionary))
        {
            key2Dictionary = new Dictionary<TKeys, TValue>
                {
                    { key2, value },
                };

            _internalDictionary.Add(key1, key2Dictionary);
        }
        else if (key2Dictionary != null)
        {
            _ = key2Dictionary.TryAdd(key2, value);
        }
        else
        {
            throw new InvalidOperationException();
        }
    }

    /// <summary>
    /// Gets the value associated with the specified keys.
    /// </summary>
    /// <param name="key1">The first key.</param>
    /// <param name="key2">The second key.</param>
    /// <param name="value">The value.</param>
    /// <returns>The value associated with the specified keys.</returns>
    public bool TryGetValue(TKeys key1, TKeys key2, out TValue value)
    {
        if (!_internalDictionary.TryGetValue(key1, out Dictionary<TKeys, TValue>? key2Dictionary))
        {
            value = default;
            return false;
        }

        return key2Dictionary != null ? key2Dictionary.TryGetValue(key2, out value) : throw new InvalidOperationException();
    }
}