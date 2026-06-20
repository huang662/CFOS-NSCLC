import os; os.environ['TF_CPP_MIN_LOG_LEVEL']='2'
import warnings; warnings.filterwarnings('ignore')
import numpy as np, h5py

h5_path = 'tmp/DEEPrior/DEEPrior/resources/HN32_OPTrmsprop_DR2_03_CPU_model.hdf5'
f = h5py.File(h5_path, 'r')
mw = f['model_weights']
weights = []

w = mw['embedding_3']['embedding_3']['embeddings:0'][()]
weights.append(np.array(w))
g = mw['conv1d_3']['conv1d_3']
weights.append(np.array(g['kernel:0'][()]))
weights.append(np.array(g['bias:0'][()]))
bg = mw['bidirectional_3']['bidirectional_3']
for d in ['forward_lstm_3', 'backward_lstm_3']:
    dd = bg[d]
    weights.append(np.array(dd['kernel:0'][()]))
    weights.append(np.array(dd['recurrent_kernel:0'][()]))
    weights.append(np.array(dd['bias:0'][()]))
g = mw['dense_3']['dense_3']
weights.append(np.array(g['kernel:0'][()]))
weights.append(np.array(g['bias:0'][()]))
f.close()
print('Weights read:', len(weights))

import tensorflow as tf
model = tf.keras.Sequential()
model.add(tf.keras.layers.Embedding(21, 16, input_length=4000))
model.add(tf.keras.layers.Conv1D(128, 5, padding='valid', activation='relu', strides=1))
model.add(tf.keras.layers.MaxPooling1D(pool_size=3))
model.add(tf.keras.layers.Dropout(0.3))
model.add(tf.keras.layers.Bidirectional(tf.keras.layers.LSTM(32, return_sequences=False)))
model.add(tf.keras.layers.Dropout(0.3))
model.add(tf.keras.layers.Dense(1, activation='sigmoid'))
model.build((None, 4000))
print('Model built, weight count:', len(model.get_weights()))
model.set_weights(weights)
print('Weights set OK')
x = np.zeros((1, 4000))
p = model.predict(x, verbose=0)
print('Pred:', float(p[0][0]))
