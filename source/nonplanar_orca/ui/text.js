// _L: a text of the page, with the values that follow it in the places {0}, {1} ... The plugin puts the text in Orca's language
// where it stands, before Orca gets the page (nonplanar_orca/lang).
window._L = function (text) {
  var values = arguments;
  return values.length < 2 ? text : text.replace(/\{(\d)\}/g, function (m, k) { return values[+k + 1]; });
};
