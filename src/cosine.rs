use std::collections::HashMap;
use serde::{Deserialize, Serialize};

#[derive(Debug, Deserialize, Serialize)]
pub struct CoverageVector {
    pub path: String,
    pub coverage: Vec<f64>,
}

#[derive(Debug, Deserialize, Serialize)]
pub struct VectorData {
    pub node_order: Vec<String>,
    pub path_vectors: Vec<CoverageVector>,
    pub read_vector: Vec<f64>,
}

pub fn cosine_similarity(v1: &[f64], v2: &[f64]) -> f64 {
    if v1.len() != v2.len() {
        return 0.0;
    }
    
    let dot_product: f64 = v1.iter()
        .zip(v2.iter())
        .map(|(a, b)| a * b)
        .sum();
    
    let norm1: f64 = v1.iter().map(|x| x * x).sum::<f64>().sqrt();
    let norm2: f64 = v2.iter().map(|x| x * x).sum::<f64>().sqrt();
    
    if norm1 == 0.0 || norm2 == 0.0 {
        0.0
    } else {
        dot_product / (norm1 * norm2)
    }
}

pub fn cosine_distance(v1: &[f64], v2: &[f64]) -> f64 {
    1.0 - cosine_similarity(v1, v2)
}

pub fn find_best_matching_genotype(
    read_vector: &[f64],
    path_vectors: &[CoverageVector],
) -> (String, f64) {
    let mut best_match = String::new();
    let mut best_distance = f64::MAX;
    
    for path_vec in path_vectors {
        let distance = cosine_distance(read_vector, &path_vec.coverage);
        if distance < best_distance {
            best_distance = distance;
            best_match = path_vec.path.clone();
        }
    }
    
    (best_match, best_distance)
}

pub fn normalize_vector(v: &mut [f64]) {
    let sum: f64 = v.iter().sum();
    if sum > 0.0 {
        for val in v.iter_mut() {
            *val /= sum;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cosine_similarity() {
        let v1 = vec![1.0, 0.0, 1.0];
        let v2 = vec![1.0, 0.0, 1.0];
        assert!((cosine_similarity(&v1, &v2) - 1.0).abs() < 1e-10);
        
        let v3 = vec![1.0, 0.0, 0.0];
        let v4 = vec![0.0, 1.0, 0.0];
        assert!((cosine_similarity(&v3, &v4) - 0.0).abs() < 1e-10);
    }
    
    #[test]
    fn test_normalize_vector() {
        let mut v = vec![1.0, 2.0, 3.0];
        normalize_vector(&mut v);
        assert!((v[0] - 1.0/6.0).abs() < 1e-10);
        assert!((v[1] - 2.0/6.0).abs() < 1e-10);
        assert!((v[2] - 3.0/6.0).abs() < 1e-10);
    }
}