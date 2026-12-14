# SO₂-PFR Simulator — UNAC
Adaptación web del motor de SO2_PFR_Colab_v2.py. El artículo definitivo es Articulo_SO2_PFR_vf4.pdf. No se ejecuta DWSIM ni se requiere Google Colab.

## Publicar en Streamlit Community Cloud
1. Crear un repositorio privado en https://github.com/new (consultar antes de divulgar por propiedad intelectual).
2. Descomprimir el ZIP y cargar **los archivos de su interior** en la raíz del repositorio, mediante Add file > Upload files > Commit changes.
3. Iniciar sesión en https://share.streamlit.io/ y conectar GitHub, concediendo acceso al repositorio privado si es requerido.
4. Crear una aplicación desde el repositorio, rama main, archivo principal app.py. En opciones avanzadas elegir una versión disponible de Python compatible, preferentemente 3.12.
5. Pulsar Deploy. Revisar los registros de instalación y probar el caso base. Mantener acceso restringido hasta contar con autorización de divulgación y agregar al docente como usuario autorizado si corresponde.
6. Copiar la URL real generada por Streamlit y compartirla con el docente. El archivo ZIP no es por sí mismo un enlace web publicado.

## Ejecución local
En una terminal, dentro de la carpeta:
```
python -m pip install -r requirements.txt
python -m streamlit run app.py
```
Abrir la dirección local que muestra la terminal. Se recomienda un entorno virtual.

## Verificación
`python verificar_modelo.py` comprueba el motor, los resultados del caso base, los datos comparativos DWSIM y la matriz de 54 escenarios. No constituye validación experimental. El intervalo térmico de ajuste no certifica validez física. DWSIM se compara usando datos archivados exclusivamente para las entradas fijas del artículo.

## Archivos
- app.py: interfaz Streamlit
- modelo_pfr.py: motor adaptado, sin dependencias de Colab
- resultados_dwsim.csv: resultados de comparación conservados del cuaderno v2
- requirements.txt: dependencias
- verificar_modelo.py: pruebas numéricas
- README.md: instrucciones

No se han publicado los archivos ni se ha creado un enlace público. La prueba del entorno web requiere instalar Streamlit y desplegar la aplicación.
